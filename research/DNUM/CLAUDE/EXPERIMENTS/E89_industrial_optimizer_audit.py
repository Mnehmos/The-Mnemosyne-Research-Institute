"""
CLAUDE-DNUM E89 — audit and extension of the E85 industrial optimizer (Verification Order 04 item 6).

Corrections and extensions relative to E85 (E85 is kept unchanged as a historical record):
  1 Latency (erratum E85-LAT): E85 assigned central designs a 1 m light path (2/c = 6.7 ns). Here latency is geometric:
    the minimum round trip across the facility, 2 R_sys/c, with R_sys = max(collector radius, radius of a sphere whose area
    equals the radiator area), plus beaming distances and inter-star separations.
  2 Mass ledger split: natural host mass (star, black hole) and natural consumption (stellar burn, host spin/mass-energy) are
    reported separately from ACQUIRED fuel (mined/processed/delivered matter) and MANUFACTURED infrastructure.
  3 Stellar harvesting vs fusion fuel: stellar 'fuel' is the star's own consumption (natural, not acquired); fusion fuel is acquired.
  4 Accretion supply: a natural host black hole (5-30 M_sun) is fed by Bondi inflow from its environment times an efficiency factor
    f_B (1e-3..1); any shortfall is delivered (acquired fuel + transport). Radiative efficiency falls in the radiatively inefficient
    regime: eta = eta_thin * min(1, mdot/0.01) with mdot the Eddington ratio (ADAF scaling, order of magnitude).
  5 Spin: magnetically arrested jets, eta_jet = P_jet/(Mdot c^2) sampled in [0.3, 1.4]; the energy comes mostly from the host's
    rotation (reservoir 0.29 M c^2 at a = 0.998), and the gas throughput is the acquired/supplied matter. Spin-down over the lifetime
    is reported.
  4b The radiatively-inefficient threshold m_crit (Eddington ratio below which eta drops) is sampled in [1e-4, 1e-2].
  4c Replacement counts only unrecycled matter (unrecycled fraction sampled in [1e-3, 0.5]).
  6 Uncertainty: 20 000 Monte Carlo draws of all engineering parameters (log-uniform ranges listed in RANGES); for each draw every
    architecture takes its best of the discrete options; rankings are reported as probabilities, with Spearman sensitivities.
Requirements as E85: useful power P_u = 1e26 W, computation 1e25 W-equivalent at 300 K (conventional, D = 1 - E84/E85 exclude deep
computing), 1 Gyr, redundancy 1.5.
Output: DATA/E89_industrial_optimizer_audit.json
"""
import json, os, platform
import numpy as np
from scipy.stats import spearmanr
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
c, sig, yr, AU, pc, Msun, Mearth, G, mp = 2.99792458e8, 5.670374419e-8, 3.15576e7, 1.495978707e11, 3.0857e16, 1.98892e30, 5.9722e24, 6.67430e-11, 1.6726e-27
P_u, P_c, life, red, Lsun = 1e26, 1e25, 1e9, 1.5, 3.828e26
RANGES = dict(  # (low, high), sampled log-uniformly unless noted
    conv_stellar=(0.15, 0.45), conv_fusion=(0.25, 0.6), conv_bh=(0.3, 0.7),
    fusion_burnup=(0.1, 0.9), reactor_W_kg=(3e2, 3e4), collector_kg_m2=(0.03, 3.0), radiator_kg_m2=(0.03, 3.0),
    collector_flux_bh=(1e5, 1e7), shield_factor=(3.0, 30.0), infra_life_yr=(1e3, 1e5), hw_W_kg=(1e2, 1e4), hw_life_yr=(20, 500),
    beam_eff_1AU=(0.7, 0.98), beam_eff_100AU=(0.4, 0.9), optics_kg_W=(1e-7, 1e-5),
    M_bh_Msun=(5.0, 30.0), n_ism_cm3=(0.1, 100.0), cs_kms=(5.0, 30.0), f_bondi=(1e-3, 1.0), eta_jet=(0.3, 1.4),
    f_col=(0.9, 0.995), delivery_J_kg=(1e8, 1e11), m_crit=(1e-4, 1e-2), unrecycled_fraction=(1e-3, 0.5))
ETA_THIN = 0.304; ETA_FUSION_FULL = 0.00712

def draw(rng):
    return {k: float(np.exp(rng.uniform(np.log(a), np.log(b)))) for k, (a, b) in RANGES.items()}

def T_eq(d_m, L=Lsun): return (L / (16 * np.pi * sig * d_m**2))**0.25

def evaluate(arch, p, opt):
    """arch in stellar, fusion, accretion, spin, hybrid_spin; opt: dict(T_ind, Lt_AU, d_AU)"""
    T_ind, Lt, d_AU = opt["T_ind"], opt["Lt_AU"], opt.get("d_AU", 1.0)
    beam = {0: 1.0, 1: p["beam_eff_1AU"], 100: p["beam_eff_100AU"]}[Lt]
    P_work = (P_u + P_c) / beam
    conv = {"stellar": p["conv_stellar"], "fusion": p["conv_fusion"]}.get(arch, p["conv_bh"])
    P_used = P_work / conv
    f_col = 1.0 if arch in ("stellar", "fusion") else p["f_col"]
    P_prim = P_used / f_col
    acquired = natural_cons = host_mass = 0.0; manuf = 0.0; transport_W = P_work * (1 - beam); R_sys = 0.0; leak_hot = P_prim * (1 - f_col)
    notes = {}
    if arch == "stellar":
        T_amb = T_eq(d_AU * AU)
        nstar = int(np.ceil(P_used / (Lsun * 0.9)))      # swarm intercepts <= 90 % of each star
        natural_cons = P_used / (ETA_FUSION_FULL * c**2) / 0.9   # the stars' own burn attributable to the collected power (not acquired)
        host_mass = nstar * Msun
        manuf += P_used / (Lsun / (4 * np.pi * (d_AU * AU)**2)) * p["collector_kg_m2"]
        R_sys = d_AU * AU; lat_extra = (nstar > 1) * pc / c * np.sqrt(nstar) * 2
        notes["n_stars"] = nstar
    elif arch == "fusion":
        T_amb = 2.7255
        acquired = P_prim / (ETA_FUSION_FULL * p["fusion_burnup"] * c**2)
        manuf += P_prim / p["reactor_W_kg"]; lat_extra = 0.0
        transport_W += acquired * p["delivery_J_kg"]        # energy to mine/deliver the fuel
    else:
        T_amb = 600.0 if Lt == 0 else 2.7255             # users beside the hostile source, or beamed away
        M_bh = p["M_bh_Msun"] * Msun; host_mass = M_bh
        L_edd = 1.26e31 * p["M_bh_Msun"]
        rho_ism = p["n_ism_cm3"] * 1e6 * mp; cs = p["cs_kms"] * 1e3
        mdot_supply = 4 * np.pi * 1.12 * (G * M_bh)**2 * rho_ism / cs**3 * p["f_bondi"]
        if arch == "accretion_thin_assumed":
            eta = ETA_THIN; mdot = P_prim / (eta * c**2); notes.update(eta_eff=eta, eddington_ratio=float(P_prim / L_edd))
        elif arch == "accretion":
            # find the mass flow that yields P_prim with the Eddington-ratio-dependent efficiency
            # eta = eta_thin * min(1, mdot_Edd_ratio / m_crit), mdot_Edd_ratio = Mdot eta_thin c^2 / L_Edd and Mdot = P/(eta c^2)
            # => eta = eta_thin * min(1, sqrt(P_prim / (m_crit L_Edd)))   (closed form; a fixed-point iteration oscillates)
            eta = ETA_THIN * min(1.0, np.sqrt(P_prim / (p["m_crit"] * L_edd)))
            mdot = P_prim / (eta * c**2)
            notes.update(eddington_ratio=float(mdot * ETA_THIN * c**2 / L_edd), eta_eff=float(eta))
            natural_cons = 0.0
        else:   # spin / hybrid_spin: MAD jets
            mdot = P_prim / (p["eta_jet"] * c**2)
            E_rot = 0.29 * M_bh * c**2
            natural_cons = P_prim / c**2 * yr                # host rotational mass-energy spent per year (natural)
            notes["spin_reservoir_fraction_used_1Gyr"] = float(P_prim * life * yr / E_rot)
        delivered = max(0.0, mdot - mdot_supply)
        acquired = delivered * yr / yr                       # kg/s for now
        notes.update(mdot_needed_kg_s=float(mdot), mdot_supply_kg_s=float(mdot_supply), supply_fraction=float(min(1, mdot_supply / mdot)))
        acquired = delivered                                  # kg/s
        transport_W += delivered * p["delivery_J_kg"]
        R_col = np.sqrt(P_used / (4 * np.pi * p["collector_flux_bh"]))
        manuf += P_used / p["collector_flux_bh"] * p["collector_kg_m2"] * p["shield_factor"]
        R_sys = R_col; lat_extra = 0.0
        natural_cons = natural_cons
        acquired = acquired * yr                              # -> kg/yr
        if arch != "accretion": pass
    if arch in ("stellar", "fusion"):
        acquired = acquired * yr if arch == "fusion" else 0.0
        natural_cons = natural_cons * yr if arch == "stellar" else natural_cons
    # radiators: conversion losses at the source, industry at the users, computation at the users (hybrid: users beamed away)
    T_amb_users = T_amb if Lt == 0 else 2.7255
    if T_ind <= 1.05 * max(T_amb, T_amb_users): return None
    A1 = (P_used - P_work) / (0.9 * sig * (T_ind**4 - T_amb**4))
    A2 = P_u / (0.9 * sig * (T_ind**4 - T_amb_users**4))
    T_c = 300.0 if 300.0 > 1.05 * T_amb_users else 1.05 * T_amb_users * 1.0001
    if T_c > 3500: return None
    Pc_eff = P_c * T_c / 300.0
    A3 = Pc_eff / (0.9 * sig * (T_c**4 - T_amb_users**4))
    manuf += (A1 + A2 + A3) * p["radiator_kg_m2"]
    shield_users = p["shield_factor"] if (Lt == 0 and arch in ("accretion", "accretion_thin_assumed", "spin", "hybrid_spin")) else 1.0
    m_hw = Pc_eff / p["hw_W_kg"] * red * shield_users
    manuf += m_hw + (P_work * p["optics_kg_W"] if Lt > 0 else 0.0)
    repl = (m_hw / p["hw_life_yr"] + (manuf - m_hw) / p["infra_life_yr"]) * p["unrecycled_fraction"]   # new matter needed after recycling
    # geometry: source system radius and the user system radius (radiator sphere); latency = round trip across the larger + beaming
    R_users = np.sqrt((A2 + A3) / (4 * np.pi))
    R_src = max(R_sys, np.sqrt(A1 / (4 * np.pi)))
    latency = 2 * (max(R_users, R_src) if Lt == 0 else R_users) / c + 2 * Lt * AU / c + lat_extra
    entropy = (P_used - P_work) / T_ind + P_u / T_ind + Pc_eff / T_c
    observable = P_used - P_work + P_u + Pc_eff + leak_hot
    return dict(acquired_fuel_kg_yr=acquired, natural_consumption_kg_yr=natural_cons, host_mass_kg=host_mass,
                manufactured_kg=manuf, replacement_kg_yr=repl, transport_W=transport_W, entropy_W_K=entropy,
                observable_W=observable, latency_s=latency, notes=notes)

OPTS = {"stellar": [dict(T_ind=T, Lt_AU=0, d_AU=d) for T in (300.0, 1000.0) for d in (0.3, 1.0, 3.0)],
        "fusion": [dict(T_ind=T, Lt_AU=0) for T in (300.0, 1000.0)],
        "accretion": [dict(T_ind=1000.0, Lt_AU=0)] + [dict(T_ind=T, Lt_AU=L) for T in (300.0, 1000.0) for L in (1, 100)],
        "accretion_thin_assumed": [dict(T_ind=1000.0, Lt_AU=0)] + [dict(T_ind=T, Lt_AU=L) for T in (300.0, 1000.0) for L in (1, 100)],
        "spin": [dict(T_ind=1000.0, Lt_AU=0)],
        "hybrid_spin": [dict(T_ind=T, Lt_AU=L) for T in (300.0, 1000.0) for L in (1, 100)]}
KEYS = ["acquired_fuel_kg_yr", "manufactured_kg", "replacement_kg_yr", "transport_W", "entropy_W_K", "observable_W", "latency_s"]

def best_of(arch, p, key):
    vals = [e for o in OPTS[arch] for e in [evaluate(arch, p, o)] if e]
    return min(vals, key=lambda e: e[key]) if vals else None

rng = np.random.default_rng(89)
ND = 20000
store = {a: {k: [] for k in KEYS + ["natural_consumption_kg_yr", "host_mass_kg"]} for a in OPTS}
params = []; rank_events = dict(spin_lt_fusion_acq=0, accretion_lt_fusion_acq=0, accretion_fully_natural=0, spin_fully_natural=0,
                                accretion_lt_fusion_manuf=0, fusion_lt_stellar_latency=0)
nat_frac = {"accretion": [], "spin": []}; eff_acc = []
for i in range(ND):
    p = draw(rng); params.append(p)
    bests = {}
    for a in OPTS:
        for k in KEYS:
            e = best_of(a, p, k)
            store[a][k].append(e[k] if e else np.nan)
        e0 = best_of(a, p, "acquired_fuel_kg_yr")
        store[a]["natural_consumption_kg_yr"].append(e0["natural_consumption_kg_yr"]); store[a]["host_mass_kg"].append(e0["host_mass_kg"])
        bests[a] = e0
    rank_events["spin_lt_fusion_acq"] += bests["spin"]["acquired_fuel_kg_yr"] < bests["fusion"]["acquired_fuel_kg_yr"]
    rank_events["accretion_lt_fusion_acq"] += bests["accretion"]["acquired_fuel_kg_yr"] < bests["fusion"]["acquired_fuel_kg_yr"]
    rank_events["accretion_fully_natural"] += bests["accretion"]["acquired_fuel_kg_yr"] == 0
    rank_events["spin_fully_natural"] += bests["spin"]["acquired_fuel_kg_yr"] == 0
    rank_events["accretion_lt_fusion_manuf"] += store["accretion"]["manufactured_kg"][-1] < store["fusion"]["manufactured_kg"][-1]
    rank_events.setdefault("accretion_radiative_lt_fusion_acq", 0); rank_events["accretion_radiative_lt_fusion_acq"] += bests["accretion"]["acquired_fuel_kg_yr"] < bests["fusion"]["acquired_fuel_kg_yr"]
    rank_events["fusion_lt_stellar_latency"] += store["fusion"]["latency_s"][-1] < store["stellar"]["latency_s"][-1]
    nat_frac.setdefault("thin", []).append(bests["accretion_thin_assumed"]["notes"]["supply_fraction"]); nat_frac["accretion"].append(bests["accretion"]["notes"]["supply_fraction"]); nat_frac["spin"].append(bests["spin"]["notes"]["supply_fraction"])
    eff_acc.append(bests["accretion"]["notes"]["eta_eff"])
def q(a): a = np.asarray(a, float); a = a[np.isfinite(a)]; return dict(p5=float(np.percentile(a, 5)), p50=float(np.median(a)), p95=float(np.percentile(a, 95)))
summary = {a: {k: q(v) for k, v in store[a].items()} for a in OPTS}
# lifecycle (1 Gyr) in Earth masses, medians
lifecycle = {a: dict(acquired_fuel_Mearth=summary[a]["acquired_fuel_kg_yr"]["p50"] * life / Mearth,
                     natural_consumption_Mearth=summary[a]["natural_consumption_kg_yr"]["p50"] * life / Mearth,
                     manufactured_Mearth=summary[a]["manufactured_kg"]["p50"] / Mearth,
                     replacement_Mearth=summary[a]["replacement_kg_yr"]["p50"] * life / Mearth,
                     host_mass_Msun=summary[a]["host_mass_kg"]["p50"] / Msun) for a in OPTS}
# sensitivities (Spearman) of key outputs
P = {k: np.array([p_[k] for p_ in params]) for k in RANGES}
sens = {}
for a, k in [("accretion", "acquired_fuel_kg_yr"), ("spin", "acquired_fuel_kg_yr"), ("fusion", "acquired_fuel_kg_yr"),
             ("accretion", "manufactured_kg"), ("stellar", "manufactured_kg"), ("fusion", "manufactured_kg")]:
    y = np.array(store[a][k], float)
    rho_ = {pk: float(spearmanr(P[pk], y, nan_policy="omit").statistic) for pk in RANGES}
    sens[f"{a}:{k}"] = dict(sorted(rho_.items(), key=lambda t: -abs(t[1]) if np.isfinite(t[1]) else 0)[:4])
out = dict(experiment="E89", python=platform.python_version(), n_draws=ND, ranges=RANGES, options=OPTS, summary=summary,
           lifecycle_1Gyr_medians=lifecycle,
           probabilities={k: v / ND for k, v in rank_events.items()},
           accretion_natural_supply_fraction=q(nat_frac["accretion"]), spin_natural_supply_fraction=q(nat_frac["spin"]),
           accretion_effective_efficiency=q(eff_acc), sensitivities=sens,
           E85_latency_erratum=dict(E85_central_s=6.671e-9, corrected_central_latency_s={a: summary[a]["latency_s"] for a in OPTS}))
json.dump(out, open(os.path.join(ROOT, "DATA", "E89_industrial_optimizer_audit.json"), "w"), indent=1, default=float)
for a in OPTS: print(a, {k: f"{summary[a][k]['p50']:.2e}" for k in KEYS + ["natural_consumption_kg_yr"]})
print(out["probabilities"]); print(out["accretion_natural_supply_fraction"], out["spin_natural_supply_fraction"], out["accretion_effective_efficiency"])
print(json.dumps(lifecycle, indent=0)); print(json.dumps(sens, indent=0))
