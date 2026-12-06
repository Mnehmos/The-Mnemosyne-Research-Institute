"""
CLAUDE-DNUM E117 — self-powered starved black-hole hosts: can Blandford-Znajek (BZ) extraction of P = 1e26 W be sustained
at the low inflow rates assumed in E106? (Verification Order 07, E117; PRS07 section I.06.)

REJECTION CRITERIA (fixed before computing): the "self-powered starved host" hypothesis FAILS for a host/power pair if any of
  R1  the horizon flux needed for P exceeds the magnetically-arrested (MAD) saturation flux carried by the available inflow,
      i.e. the inflow needed exceeds the natural (assumed) inflow;
  R2  holding that flux WITHOUT inflow needs a confining structure whose magnetic stress exceeds 1e11 Pa (beyond any known
      material; E88 strength scale) or whose field energy exceeds the industry's energy budget over 1 Gyr;
  R3  the spin reservoir is depleted (a falls below 0.1) within 1 Gyr, including MAD spin-down by the natural inflow;
  R4  the radiative output of the required inflow exceeds the industry's own waste heat (no concealment gain).

Physics (Gaussian units inside, SI reported):
  P_BZ = (k / 4 pi c) Phi^2 Omega_H^2 f(w),  w = Omega_H r_g / c = a / (2 (1 + sqrt(1 - a^2))),
  f(w) = 1 + 1.38 w^2 - 9.2 w^4 (high-spin correction), k in [0.044, 0.053] (paraboloidal .. split monopole).
  MAD saturation: Phi_MAD = phi_MAD sqrt(Mdot c) r_g, phi_MAD in [40, 60]; hence eta_MAD = P/(Mdot c^2) = (k/4pi) phi^2 w^2 f.
  Flux held externally: B_H ~ Phi / (pi r_H^2 ...) estimated as Phi / (2 pi r_H^2) (hemisphere); confining magnetic stress
  B^2/8pi; field energy ~ (B_H^2/8pi) (4/3 pi (3 r_H)^3 - ...) order of magnitude.
  Spin evolution under MAD inflow: da/dlnM = s(a); MAD spin-down s ~ -5 .. -10 at a = 0.9 with equilibrium a_eq ~ 0.03-0.07
  (GRMHD fits recalled from memory: Tchekhovskoy et al. 2010/2011, Narayan et al. 2022 -- NOT re-read; MISSING_SOURCES 50).
  Radiative efficiency of hot inflow: eps_rad ~ 0.1 * min(1, lam / 1e-2)  (ADAF scaling, order of magnitude), bracketed x10.
Constants recalled, not re-derived: Eddington luminosity 1.26e31 W per Msun.
Output: DATA/E117_starved_bz_hosts.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.674e-8; c = 2.99792458e10; Msun = 1.98892e33; yr = 3.15576e7          # cgs
P_SI = 1e26; P = P_SI * 1e7                                                   # erg/s
LEDD_PER_MSUN = 1.26e38                                                       # erg/s


def w_of(a):
    return a / (2 * (1 + np.sqrt(1 - a * a)))


def f_of(w):
    return 1 + 1.38 * w**2 - 9.2 * w**4


rows = []
for Msol in (10.0, 4.3e6, 1e9):
    for a in (0.5, 0.9, 0.99):
        rg = G * Msol * Msun / c**2; rH = rg * (1 + np.sqrt(1 - a * a)); w = w_of(a); OmH = w * c / rg
        for k in (0.044, 0.053):
            Phi = np.sqrt(4 * np.pi * c * P / (k * OmH**2 * f_of(w)))                      # G cm^2
            for phi in (40.0, 60.0):
                eta = k / (4 * np.pi) * phi**2 * w**2 * f_of(w)
                Mdot = P / (eta * c**2)                                                      # g/s
                lam = Mdot * 0.1 * c**2 / (LEDD_PER_MSUN * Msol)
                B = Phi / (2 * np.pi * rH**2)                                                # G
                stress_Pa = B**2 / (8 * np.pi) * 0.1                                         # erg/cm^3 -> Pa
                Efield_J = B**2 / (8 * np.pi) * (4 / 3 * np.pi * ((3 * rH)**3 - rH**3)) * 1e-7
                rows.append(dict(M_Msun=Msol, a=a, k=k, phi_MAD=phi, w=float(w), Phi_Wb=float(Phi * 1e-8), eta_MAD=float(eta),
                                 Mdot_min_kg_s=float(Mdot * 1e-3), Mdot_min_Msun_yr=float(Mdot * yr / Msun), lambda_min=float(lam),
                                 B_horizon_T=float(B * 1e-4), confining_stress_Pa=float(stress_Pa), field_energy_J=float(Efield_J),
                                 field_energy_over_Gyr_output=float(Efield_J / (P_SI * 1e9 * yr))))
out = dict(experiment="E117", python=platform.python_version(), P_W=P_SI, rows=rows)

# R1: compare with the E106 assumed natural inflow lambda_nat in [1e-7, 1e-5] (E106 line: lam = 10**U(-7, -5))
r1 = [r for r in rows if r["M_Msun"] == 1e9]
out["R1_flux_supply"] = dict(lambda_min_range=[min(r["lambda_min"] for r in r1), max(r["lambda_min"] for r in r1)],
                             lambda_nat_E106=[1e-7, 1e-5],
                             margin_orders=float(np.log10(1e-7 / max(r["lambda_min"] for r in r1))),
                             natural_MAD_jet_power_W=[float(0.3 * 1e-7 * 1.26e31 * 1e9 / 0.1), float(1.4 * 1e-5 * 1.26e31 * 1e9 / 0.1)],
                             note="If the natural inflow is magnetised to MAD, its own jet power eta*Mdot_nat*c^2 exceeds 1e26 W by "
                                  "~4e7-2e10: the host is not starved of flux; the engineering problem is coupling to a jet, not supply.")
# R2: flux held without inflow
r2 = {f"{r['M_Msun']:.3g}_a{r['a']}": dict(B_T=r["B_horizon_T"], stress_Pa=r["confining_stress_Pa"], E_over_Gyr=r["field_energy_over_Gyr_output"])
      for r in rows if r["k"] == 0.044 and r["phi_MAD"] == 40.0}
out["R2_external_flux"] = dict(cases=r2, stress_limit_Pa=1e11,
                               note="No-hair: with no inflow pressure the horizon flux is lost on ~10-100 r_g/c; it must be "
                                    "confined by external currents carrying stress B^2/8pi near 3 r_H.")
# R3: spin depletion over 1 Gyr: BZ extraction plus MAD spin-down by natural inflow
spin = []
for Msol in (4.3e6, 1e9):
    for lam_nat in (1e-7, 1e-5, 1e-3):
        Mdot_nat = lam_nat * LEDD_PER_MSUN * Msol / (0.1 * c**2)                       # g/s
        for s_mad in (-5.0, -10.0):
            # da/dt = s * Mdot/M  (s < 0 spin-down, relaxing toward a_eq ~ 0.05); integrate exactly for constant Mdot
            M0 = Msol * Msun; t = 1e9 * yr; dlnM = np.log1p(Mdot_nat * t / M0)
            a_end = 0.05 + (0.9 - 0.05) * np.exp(s_mad / (0.9 - 0.05) * dlnM)             # linear relaxation model
            spin.append(dict(M_Msun=Msol, lambda_nat=lam_nat, s=s_mad, a_end_1Gyr=float(a_end),
                             efold_time_yr=float((0.9 - 0.05) / abs(s_mad) * M0 / Mdot_nat / yr)))
Erot = lambda Msol, a: Msol * Msun * c**2 * 1e-7 * (1 - np.sqrt((1 + np.sqrt(1 - a * a)) / 2))
out["R3_spin"] = dict(rows=spin, extraction_only_lifetime_yr={f"{m:.3g}": float(Erot(m, 0.9) / P_SI / yr) for m in (10.0, 4.3e6, 1e9)})
# R4: radiative output of the minimal inflow
r4 = []
for r in rows:
    if r["k"] == 0.044 and r["phi_MAD"] == 40.0:
        eps = 0.1 * min(1.0, r["lambda_min"] / 1e-2)
        L = eps * r["Mdot_min_kg_s"] * (c / 100)**2
        r4.append(dict(M_Msun=r["M_Msun"], a=r["a"], L_inflow_W=float(L), L_hi_W=float(10 * L), ratio_to_P=float(10 * L / P_SI)))
out["R4_radiation"] = r4
fail = dict(R1=bool(out["R1_flux_supply"]["margin_orders"] < 0),
            R2_all_hosts=bool(all(v["stress_Pa"] > 1e11 for v in r2.values())),
            R2_any_host=bool(any(v["stress_Pa"] > 1e11 for v in r2.values())),
            R3_1e9_at_lam_1e_5=bool(min(s["a_end_1Gyr"] for s in spin if s["M_Msun"] == 1e9 and s["lambda_nat"] == 1e-5) < 0.1),
            R4=bool(any(x["ratio_to_P"] > 1 for x in r4)))
out["rejection_tests"] = fail
out["verdict"] = ("Flux supply is not binding for E106's assumed natural inflow (R1 passes by ~8 orders): a MAD inflow at "
                  "lambda ~ 1e-15 already carries enough flux for 1e26 W, and the inflow's own radiation is negligible (R4 passes). "
                  "Spin is not depleted in 1 Gyr for lambda_nat <= 1e-5 (R3 passes). Holding the flux WITHOUT inflow (R2) needs "
                  "B_H ~ 50-70 T (confining stress ~1-2 GPa at ~3 r_H) for 10 Msun -- strong-material regime, not excluded -- and "
                  "only ~1e-4 T (4e6 Msun) or ~5e-7 T (1e9 Msun) for supermassive hosts; field energy is <= 1e-10 of the Gyr output. The open problem is engineering: coupling "
                  "a terawatt-to-1e26 W load to a jet/BZ circuit, not flux or spin supply. GRMHD coefficients recalled, not re-read.")
print(json.dumps({k: out[k] for k in ("R1_flux_supply", "rejection_tests")}, indent=1, default=float))
for k, v in r2.items():
    print(k, f"B={v['B_T']:.3g} T stress={v['stress_Pa']:.3g} Pa E/Gyr={v['E_over_Gyr']:.3g}")
for s in spin:
    print(s)
json.dump(out, open(os.path.join(ROOT, "DATA", "E117_starved_bz_hosts.json"), "w"), indent=1, default=float)
