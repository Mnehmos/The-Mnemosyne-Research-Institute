"""
CLAUDE-DNUM E19 — Cold-ballast lifecycle: entropy capacity, re-cooling exergy and supply (Directive 06 item 7).

  E19-A  Specific entropy capacity Delta s (20 K liquid -> 300 K) and minimum re-cooling work
         W_min = T_rej Delta s - Delta h for heat rejection at T_rej (300 K: the waste system itself).
  E19-B  Passive re-cooling by radiation at T_cold: radiator area per W of ballast heat vs a 300 K radiator
         rejecting the same waste heat directly.
  E19-C  Supply: required 1.587e-3 Msun/yr (1e26 W, 1 MJ/kg; preserved from CP02) vs natural supply scales
         (literature order-of-magnitude values, flagged as such).
Output: DATA/E19_ballast_exergy.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sig = 5.670374419e-8
out = dict(experiment="E19", python=platform.python_version())
A = {}
import CoolProp.CoolProp as CP
for fl in ["Hydrogen", "ParaHydrogen"]:
    h0, s0 = CP.PropsSI("H", "T", 20, "Q", 0, fl), CP.PropsSI("S", "T", 20, "Q", 0, fl)
    h1, s1 = CP.PropsSI("H", "T", 300, "P", 1e5, fl), CP.PropsSI("S", "T", 300, "P", 1e5, fl)
    dh, ds = h1 - h0, s1 - s0
    A[fl] = dict(dh_MJkg=dh / 1e6, ds_kJkgK=ds / 1e3, W_min_rej300_MJkg=(300 * ds - dh) / 1e6, W_over_dh=(300 * ds - dh) / dh,
                 entropy_per_J_vs_300K_radiator=(ds / dh) / (4 / 3 / 300))
# water: ice table (approx, as E15) + fusion + CoolProp liquid
T_ice = np.array([20, 50, 100, 150, 200, 250, 273.16]); cp_ice = np.array([100, 410, 860, 1210, 1530, 1890, 2090])
dh_ice = np.trapezoid(cp_ice, T_ice); ds_ice = np.trapezoid(cp_ice / T_ice, T_ice)
dh_l = CP.PropsSI("H", "T", 300, "P", 1e5, "Water") - CP.PropsSI("H", "T", 273.16, "Q", 0, "Water")
ds_l = CP.PropsSI("S", "T", 300, "P", 1e5, "Water") - CP.PropsSI("S", "T", 273.16, "Q", 0, "Water")
dh = dh_ice + 333550 + dh_l; ds = ds_ice + 333550 / 273.16 + ds_l
A["Water_approx"] = dict(dh_MJkg=dh / 1e6, ds_kJkgK=ds / 1e3, W_min_rej300_MJkg=(300 * ds - dh) / 1e6, W_over_dh=(300 * ds - dh) / dh,
                         entropy_per_J_vs_300K_radiator=(ds / dh) / (4 / 3 / 300))
out["E19-A"] = dict(rows=A, note=("W_over_dh > 0 means re-cooling the ballast with the 300 K system costs more work than the "
                                  "heat it absorbed; cold ballast is useful only if it arrives cold. entropy_per_J compares the "
                                  "ballast's entropy uptake per joule with the radiated entropy 4/(3T) of a 300 K radiator."))
B = {}
for Tc in [3.0, 20.0, 50.0]:
    B[f"T_cold={Tc}"] = dict(flux_W_m2=sig * Tc ** 4, area_ratio_vs_300K=(300.0 / Tc) ** 4)
B["area_300K_radiator_m2_for_1e26W"] = 1e26 / (sig * 300 ** 4)
out["E19-B"] = B
mdot = 1e26 / 1e6 * 3.15576e7 / 1.98847e30
out["E19-C"] = dict(required_Msun_yr=mdot,
                    literature_order_of_magnitude=dict(SgrA_Bondi_Msun_yr=1e-5, SgrA_near_horizon_Msun_yr=1e-8,
                                                       CMZ_molecular_mass_Msun=5e7,
                                                       note="order-of-magnitude literature values, not audited here"),
                    ratio_to_Bondi=mdot / 1e-5, ratio_to_horizon=mdot / 1e-8, CMZ_supply_years=5e7 / mdot)
json.dump(out, open(os.path.join(ROOT, "DATA", "E19_ballast_exergy.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
