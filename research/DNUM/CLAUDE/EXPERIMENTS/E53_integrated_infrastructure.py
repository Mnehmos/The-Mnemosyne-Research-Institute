"""
CLAUDE-DNUM E53 — Directive 17 item 2: integrated industrial architectures with COUPLED fuel, conversion, waste-heat,
entropy, material, replacement, angular-momentum and reliability ledgers, with a units audit (pint).

Correction of CP11/E49-B (raised by the collective synthesis): E49-B sized every radiator for Q = P_u (waste heat = useful
output). Here the heat load is computed: primary power P_p = P_u / (eta_c * A_v) (A_v availability oversizing applies to
installed capacity, not energy), conversion waste (1 - eta_c) P_p, and the useful work itself is dissipated locally when
it is consumed (computation, manufacturing, habitation): Q = P_p (local consumption) or Q = P_p - P_u (work exported, e.g.
beamed). Radiators reject Q at T_r into a background T_bg: A_r = Q / (eps sigma (T_r^4 - T_bg^4)).

Conversion (ASSUMPTIONS, stated per route):
  thermal route: radiation (star, accretion disc, X-rays) or reactor heat absorbed in material at T_abs <= 1500 K
     (materials limit); eta_c = f_pr * (1 - T_r/T_abs), f_pr = 0.6 of Carnot. The source temperature then does NOT enter;
     collector area A_c = P_p / (sigma T_abs^4) * k_c (k_c = 2: two-sided absorber/re-emitter, order-of-magnitude).
  direct route (spin extraction via Blandford–Znajek Poynting flux, electrodynamic conversion): eta_c = 0.5–0.9
     (ASSUMPTION; no demonstrated converter); fuel = accreted mass that threads the flux, jet efficiency per accreted rest
     mass eta_jet = 0.3–1.4 (MAD simulations, L30; 1.4 at a = 0.99).
Fuel mass over T: fusion 0.0071 (H -> He), accretion 1 - E_isco (0.057 / 0.155 / 0.321 at a = 0 / 0.9 / 0.998),
  star: none (star's own), spin route: M_fuel = E_p / (eta_jet c^2) plus spin-down of the hole (angular-momentum ledger).
Materials: areal densities mu_c = mu_r = 0.1–1 kg m^-2; reactor specific power 1e3–1e4 W/kg; lifetimes (collectors/
  radiators 1e4 yr, reactors 100 yr); recycling fraction r_c = 0.9–0.99; replacement throughput = mass * T/L * (1 - r_c).
Matched useful output P_u = 1e26, 1e28, 1e30, 1e32 W for T = 1 Gyr; star = Sun-like (3.828e26 W) — above L_sun the star
  route becomes N stars (distributed; reported as count and spread).
Output: DATA/E53_integrated_infrastructure.json
"""
import json, os, sys, platform
import numpy as np
import pint

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
u = pint.UnitRegistry()
sigma = 5.670374e-8 * u.W / u.m**2 / u.K**4; cl = 2.99792458e8 * u.m / u.s
Msun = 1.98892e30 * u.kg; Mearth = 5.972e24 * u.kg; Lsun = 3.828e26 * u.W; yr = 3.15576e7 * u.s
out = dict(experiment="E53", python=platform.python_version(), pint=pint.__version__)

def eta_thermal(T_abs, T_r, f_pr=0.6): return f_pr * (1 - T_r / T_abs)
def ledger(route, Pu, T, T_r=300 * u.K, T_bg=3 * u.K, T_abs=1500 * u.K, mu=0.3 * u.kg / u.m**2, life_area=1e4 * yr,
           recyc=0.95, Av=0.9, export=False, eta_direct=0.7, eta_jet=1.0, a=0.998, M_bh=10 * Msun):
    r = dict(route=route)
    if route == "direct_BZ":
        eta_c = eta_direct
    else:
        eta_c = eta_thermal(T_abs, T_r)
    Pp = (Pu / eta_c).to(u.W)
    Ep = (Pp * T).to(u.J)
    Q = (Pp - Pu if export else Pp).to(u.W)
    A_r = (Q / (sigma * (T_r**4 - T_bg**4))).to(u.m**2)
    A_c = (2 * Pp / (sigma * T_abs**4)).to(u.m**2) if route in ("star", "accretion", "fusion") else 0 * u.m**2
    if route == "fusion":
        fuel = (Ep / (0.0071 * cl**2)).to(u.kg); reactor = (Pp / (3e3 * u.W / u.kg)).to(u.kg)
        A_c = 0 * u.m**2      # reactor heat goes straight to the engine
    elif route == "accretion":
        eta_acc = 1 - K.circular_E_L(K.r_isco(a), a)[0]
        fuel = (Ep / (eta_acc * cl**2)).to(u.kg); reactor = 0 * u.kg
        r["eta_acc"] = float(eta_acc)
    elif route == "direct_BZ":
        fuel = (Ep / (eta_jet * cl**2)).to(u.kg); reactor = (Pp / (1e4 * u.W / u.kg)).to(u.kg)   # converter mass
        Erot = ((1 - K.irreducible_mass(a)) * M_bh * cl**2).to(u.J)
        r["spin_energy_fraction_used"] = float((Ep / Erot).to(""))
        r["note"] = "spin route needs accreting plasma + magnetic flux; converter is hypothetical"
    elif route == "star":
        fuel = 0 * u.kg; reactor = 0 * u.kg
        r["stars_needed"] = float(np.ceil((Pp / Lsun).to("").magnitude))
    infra = (mu * (A_r + A_c) + reactor).to(u.kg)
    repl = (mu * (A_r + A_c) * (T / life_area).to("") * (1 - recyc)).to(u.kg)
    S_rate = (Q / T_r).to(u.W / u.K)
    r.update(eta_c=float(eta_c), P_primary_W=float(Pp.m), E_primary_J=float(Ep.m), waste_heat_W=float(Q.m),
             radiator_area_m2=float(A_r.m), collector_area_m2=float(A_c.m), fuel_kg=float(fuel.m),
             fuel_Mearth=float((fuel / Mearth).to("").m), infrastructure_kg=float(infra.m),
             replacement_kg=float(repl.m), total_mass_throughput_kg=float((fuel + infra + repl).m),
             entropy_rate_W_per_K=float(S_rate.m), installed_capacity_W=float((Pp / Av).m))
    return r
res = {}
for Pu_ in [1e26, 1e28, 1e30, 1e32]:
    for route in ["star", "fusion", "accretion", "direct_BZ"]:
        res[f"Pu={Pu_:g}|{route}"] = ledger(route, Pu_ * u.W, 1e9 * yr)
out["matched_output"] = res
# sensitivity: export vs local consumption, radiator temperature, recycling
sens = {}
for k, kw in {"export work": dict(export=True), "T_r = 100 K": dict(T_r=100 * u.K), "T_r = 1000 K": dict(T_r=1000 * u.K),
              "recycling 0.5": dict(recyc=0.5), "mu = 1 kg/m2": dict(mu=1 * u.kg / u.m**2)}.items():
    for route in ["star", "fusion", "accretion", "direct_BZ"]:
        sens[f"{k}|{route}"] = ledger(route, 1e26 * u.W, 1e9 * yr, **kw)
out["sensitivity_Pu=1e26"] = sens
# units audit: dimensional identities
audit = dict(
    radiator=str((1e26 * u.W / (sigma * (300 * u.K)**4)).to_base_units().units),
    energy=str((1e26 * u.W * 1e9 * yr).to_base_units().units),
    fuel=str((1e26 * u.W * yr / cl**2).to_base_units().units),
    entropy_rate=str((1e26 * u.W / (300 * u.K)).to_base_units().units),
    E_required_J=float((1e26 * u.W * 1e9 * yr).to(u.J).m),
    synthesis_check_fusion_0p0071_Mearth=float((1e26 * u.W * 1e9 * yr / (0.0071 * cl**2) / Mearth).to("").m))
out["units_audit"] = audit
json.dump(out, open(os.path.join(ROOT, "DATA", "E53_integrated_infrastructure.json"), "w"), indent=1, default=float)
print(audit)
for k, v in res.items():
    print(k, f"eta {v['eta_c']:.2f} Q {v['waste_heat_W']:.2e} Ar {v['radiator_area_m2']:.2e} fuel {v['fuel_Mearth']:.3g} ME infra {v['infrastructure_kg']:.2e} repl {v['replacement_kg']:.2e}", v.get("stars_needed", ""), v.get("spin_energy_fraction_used", ""))
for k, v in sens.items():
    if "star" in k or "accretion" in k: print(k, f"Q {v['waste_heat_W']:.2e} Ar {v['radiator_area_m2']:.2e} repl {v['replacement_kg']:.2e}")
