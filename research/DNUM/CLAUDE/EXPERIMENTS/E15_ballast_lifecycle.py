"""
CLAUDE-DNUM E15 — cold-ballast lifecycle audit (tests NEON CP03 sec. 6) and node constants (sec. 7).

  E15-A  Ballast specific enthalpy 20 K -> 300 K: H2 (CoolProp), water (ice table + CoolProp liquid).
  E15-B  Plunge time from rest at 10 r_g to the horizon (Schwarzschild proper time, exact cycloid) vs NEON's.
  E15-C  Radiative-leak radius R_p >= 3 eps sigma T^4 t H / (rho dh); tidal stress at 2 r_g.
  E15-D  Ablation energy flux: NEON electron-thermal flux vs ion-thermal (two-temperature RIAF) and ram flux.
  E15-E  De-orbit break-even speed; orbital speed at 1 pc; capture angular momentum.
  E15-F  Liouville ceiling at M87* (NEON 1.27e31 W vs CP02 1.436e31 W).
Output: DATA/E15_ballast_lifecycle.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, kB, mp_, sig = 6.67430e-11, 299792458.0, 1.98847e30, 1.380649e-23, 1.67262192e-27, 5.670374419e-8
pc, day = 3.0856775814913673e16, 86400.0
hosts = {"SgrA*_4.0e6": 4.0e6, "SgrA*_4.3e6": 4.3e6, "M87*_6.5e9": 6.5e9}
tg = {k: G * m * Msun / c ** 3 for k, m in hosts.items()}
rg = {k: G * m * Msun / c ** 2 for k, m in hosts.items()}
out = dict(experiment="E15", python=platform.python_version(), numpy=np.__version__, r_g_over_c_s=tg)

# ---- A: enthalpies ----
A = {}
try:
    import CoolProp.CoolProp as CP
    A["H2_normal_20Kliq_to_300K_1bar_MJkg"] = (CP.PropsSI("H", "T", 300, "P", 1e5, "Hydrogen") - CP.PropsSI("H", "T", 20, "Q", 0, "Hydrogen")) / 1e6
    A["H2_para_20Kliq_to_300K_1bar_MJkg"] = (CP.PropsSI("H", "T", 300, "P", 1e5, "ParaHydrogen") - CP.PropsSI("H", "T", 20, "Q", 0, "ParaHydrogen")) / 1e6
    A["water_liquid_273.16_to_300_MJkg"] = (CP.PropsSI("H", "T", 300, "P", 1e5, "Water") - CP.PropsSI("H", "T", 273.16, "Q", 0, "Water")) / 1e6
    A["water_vapour_pressure_300K_Pa"] = CP.PropsSI("P", "T", 300, "Q", 0, "Water")
    A["CoolProp"] = CP.get_global_param_string("version")
except Exception as ex:  # pragma: no cover
    A["CoolProp_error"] = repr(ex)
# ice Ih heat capacity, approximate literature values (J/kg/K) — low-precision check only (+-5%)
T_ice = np.array([20, 50, 100, 150, 200, 250, 273.16])
cp_ice = np.array([100, 410, 860, 1210, 1530, 1890, 2090])
A["ice_20_to_273_MJkg_approx"] = float(np.trapezoid(cp_ice, T_ice) / 1e6)
A["ice_fusion_MJkg"] = 0.33355
A["water_total_20_to_300_MJkg_approx"] = A["ice_20_to_273_MJkg_approx"] + 0.33355 + A.get("water_liquid_273.16_to_300_MJkg", 0.1127)
A["neon_values_MJkg"] = dict(rock=0.18, water=0.78, H2=4.0)
out["E15-A"] = A

# ---- B: plunge time ----
R0 = 10.0
eta = np.arccos(2 * 2.0 / R0 - 1)
tau_rest = np.sqrt(R0 ** 3 / 8) * (eta + np.sin(eta))             # proper time from rest at R0 to r = 2
tau_parab = (2 / 3) * (R0 ** 1.5 - 2 ** 1.5) / np.sqrt(2)         # E = 1 infall from R0 to 2
neon_like = np.sqrt(R0 ** 3 / 2)                                   # sqrt(r^3 / 2GM): reproduces NEON's 440 s / 8.2 d
B = dict(tau_rest_rg_c=tau_rest, tau_parabolic_rg_c=tau_parab, sqrt_r3_over_2_rg_c=neon_like,
         ratio_rest_to_neon=tau_rest / neon_like,
         seconds={k: dict(rest=tau_rest * t, parabolic=tau_parab * t, neon_formula=neon_like * t) for k, t in tg.items()},
         neon_claim=dict(SgrA_s=440.0, M87_days=8.2))
out["E15-B"] = B

# ---- C: leak radius and tides ----
T, rho, dh, H = 300.0, 1e3, 1e6, 1e4
Rp = lambda t: 3 * sig * T ** 4 * t * H / (rho * dh)
C = {}
for k in ["SgrA*_4.0e6", "M87*_6.5e9"]:
    for lab, t in [("neon_t", neon_like * tg[k]), ("exact_rest_t", tau_rest * tg[k])]:
        R = Rp(t)
        grad = c ** 2 / (4 * rg[k] ** 2)            # 2GM/r^3 at r = 2 r_g
        C[f"{k}|{lab}"] = dict(t_s=t, R_p_min_m=R, tidal_stress_Pa_at_Rp=rho * grad * R ** 2 / 2,
                               tidal_stress_Pa_R100m=rho * grad * 100 ** 2 / 2)
out["E15-C"] = C

# ---- D: ablation flux ----
h_abl = 1e7   # J/kg: the value that reproduces NEON's 18 m and 290 m
D = {}
for k, n_cc, Te in [("SgrA*_4.0e6", 1e7, 1e10), ("M87*_6.5e9", 1e5, 1e10)]:
    n = n_cc * 1e6
    t = tau_rest * tg[k]
    F_e = n * kB * Te * c
    row = dict(n_m3=n, F_electron_neon=F_e, depth_neon_t_m=F_e * neon_like * tg[k] / (rho * h_abl), depth_exact_t_m=F_e * t / (rho * h_abl))
    for Ti in [1e11, 1e12]:
        vth = np.sqrt(8 * kB * Ti / (np.pi * mp_))
        Fi = n * kB * Ti * vth
        row[f"F_ion_Ti={Ti:.0e}"] = Fi; row[f"depth_ion_Ti={Ti:.0e}_m"] = Fi * t / (rho * h_abl)
    for vr in [0.1, 0.3]:
        Fr = 0.5 * n * mp_ * (vr * c) ** 3
        row[f"F_ram_vrel={vr}c"] = Fr; row[f"depth_ram_vrel={vr}c_m"] = Fr * t / (rho * h_abl)
    D[k] = row
out["E15-D"] = dict(rows=D, h_ablation_J_kg=h_abl, rho=rho)

# ---- E: de-orbit ----
E = {}
for dhv in [0.18e6, 0.74e6, 1e6, 3.96e6]:
    E[f"v_breakeven_kms|dh={dhv:.2e}"] = np.sqrt(2 * dhv) / 1e3
for k in ["SgrA*_4.0e6", "SgrA*_4.3e6"]:
    v = np.sqrt(G * hosts[k] * Msun / pc)
    E[f"v_orb_1pc_pointmass_kms|{k}"] = v / 1e3
    E[f"half_v2_over_1MJkg|{k}"] = 0.5 * v ** 2 / 1e6
    E[f"max_tangential_v_for_capture_ms|{k}"] = 4 * rg[k] * c / pc
out["E15-E"] = E

# ---- F: Liouville ceiling ----
P = lambda M, T=300.0: 108 * np.pi * sig * T ** 4 * (G * M * Msun / c ** 2) ** 2
out["E15-F"] = dict(P_M87_6p5e9=P(6.5e9), neon=1.27e31, ratio=1.27e31 / P(6.5e9),
                    mass_implied_by_neon=6.5e9 * np.sqrt(1.27e31 / P(6.5e9)))
json.dump(out, open(os.path.join(ROOT, "DATA", "E15_ballast_lifecycle.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
