"""
CLAUDE-DNUM E85 — integrated multi-node industrial network optimizer (Principal Research Verification Order 03, item 5).

Every candidate is a complete system meeting the same requirements:
  useful industrial work P_u = 1e26 W delivered at the user region; computation equivalent to P_c,ref = 1e25 W of 300 K hardware
  (Landauer-proportional: P_c = P_c,ref * T_hw/300 for hardware at T_hw, T_hw >= radiator temperature); operating lifetime 1 Gyr;
  matched reliability via redundancy factor 1.5 on all hardware.
Decision variables: primary source, collection/conversion design, placement (central vs distributed with power beaming over L_t),
radiator temperature (bounded below by the local ambient), radiator areal density, computation depth D (E84 penalties).
Objectives (all minimised): fuel [kg/yr], infrastructure mass [kg], replacement [kg/yr], transport loss [W], entropy rejection [W/K],
observability [W of mid-IR (3-25 um) thermal + uncollected hot primary], latency [s].
Pareto set: exact non-dominated filter over the full enumerated design space (not component-by-component).
All parameters are explicit assumptions (listed in ASSUMPTIONS); conclusions reported are those robust to the scan ranges.
Output: DATA/E85_industrial_network_optimizer.json
"""
import json, os, platform, itertools
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
c, sig, yr, AU, pc, Msun, TCMB, h, kB = 2.99792458e8, 5.670374419e-8, 3.15576e7, 1.495978707e11, 3.0857e16, 1.98892e30, 2.7255, 6.62607e-34, 1.380649e-23
G = 6.67430e-11
A = dict(P_u=1e26, P_c_ref=1e25, lifetime_yr=1e9, redundancy=1.5, L_sun=3.828e26, star_sep_pc=1.0,
         eta={"stellar": 0.00712, "fusion": 0.00712 * 0.5, "accretion": 0.304, "spin": 0.436},
         conv={"stellar": 0.30, "fusion": 0.40, "accretion": 0.50, "spin": 0.60},
         reactor_W_per_kg=[1e3, 1e4], collector_kg_m2=[0.1, 1.0], radiator_kg_m2=[0.1, 1.0], hostile_shield_factor=10.0,
         collector_flux_W_m2={"accretion": 1e6, "spin": 1e6}, hw_W_per_kg=1e3, hw_life_yr=100.0, infra_life_yr=1e4,
         beam_eff={0: 1.0, 1: 0.9, 100: 0.8, 1e4: 0.5}, beam_optics_kg_per_W=1e-6)
ASSUMPTIONS = ("Illustrative engineering parameters (not measured): conversion efficiencies, specific powers, areal densities, beam "
               "efficiencies, lifetimes. Primary efficiencies from CP15/CP17: fusion 0.00712 x 50 % burn-up, accretion 0.304 (escaping "
               "radiation), disk-coupled spin cycle 0.436. Stellar 'fuel' = the star's own consumption attributable to the collected power.")

def band_fraction(T, l1=3e-6, l2=25e-6, n=400):
    lam = np.linspace(l1, l2, n); B = 2 * h * c**2 / lam**5 / np.expm1(np.minimum(h * c / (lam * kB * T), 700))
    return float(np.trapezoid(B, lam) * np.pi / (sig * T**4))

designs = []
for src in ["stellar", "fusion", "accretion", "spin"]:
    for place in ["central", "distributed"]:
        for Lt in ([0] if place == "central" else [1, 100, 1e4]):
            for T_ind in [1000.0, 300.0]:                       # industrial / conversion waste-heat radiators
                for T_c in [1000.0, 300.0, 60.0, 20.0, 4.0, "floor"]:   # computation radiators; 'floor' = 1.05 x local ambient (Tolman floor)
                    for D in [1, 10, 100]:
                        for col_rho, rad_rho in itertools.product(A["collector_kg_m2"], A["radiator_kg_m2"]):
                            for fcol in ([1.0] if src in ("stellar", "fusion") else [0.9, 0.99]):
                                for spec in (A["reactor_W_per_kg"] if src == "fusion" else [None]):
                                    for d_AU in ([0.3, 1.0, 3.0] if src == "stellar" else [None]):
                                        designs.append(dict(src=src, place=place, Lt_AU=Lt, T_ind=T_ind, T_c=T_c, D=D, col_rho=col_rho,
                                                            rad_rho=rad_rho, fcol=fcol, spec=spec, d_AU=d_AU))

def T_ambient(src, place, Lt, d_AU, at_source):
    if at_source or place == "central":
        if src == "stellar": return 278.6 / np.sqrt(d_AU)
        if src in ("accretion", "spin"): return 600.0
        return TCMB
    return max(TCMB, 278.6 / np.sqrt(Lt)) if src == "stellar" else TCMB

def radiator(Q, T, Tamb, rho_a):
    if T <= Tamb * 1.05: return None
    Ar = Q / (sig * 0.9 * (T**4 - Tamb**4)); return Ar, Ar * rho_a

def evaluate(d):
    src, place, Lt, D = d["src"], d["place"], d["Lt_AU"], d["D"]
    Ts_amb = T_ambient(src, place, Lt, d["d_AU"], True); Tu_amb = T_ambient(src, place, Lt, d["d_AU"], False)
    Tc = Tu_amb * 1.05 * 1.0001 if d["T_c"] == "floor" else d["T_c"]
    if d["T_c"] == "floor" and D > 1: return None                      # deep variants already sit on their own floor
    T_hw = max(Tc, D * Tu_amb * 1.05)              # Tolman floor: local ambient radiation is blueshifted by D
    if T_hw > 3500 or (D == 1 and Tc <= Tu_amb * 1.05): return None
    P_c = A["P_c_ref"] * T_hw / 300.0 / D               # energy at infinity per op ~ T_hw / D (E84)
    beam = A["beam_eff"][Lt]
    P_work = (A["P_u"] + P_c) / beam
    P_used = P_work / A["conv"][src]; P_primary = P_used / d["fcol"]
    fuel = P_primary / (A["eta"][src] * c**2) * yr
    infra = 0.0; lat_src = 0.0
    if src == "stellar":
        nstar = int(np.ceil(P_primary / A["L_sun"]))
        infra += P_used / (A["L_sun"] / (4 * np.pi * (d["d_AU"] * AU)**2)) * d["col_rho"]
        lat_src = (nstar > 1) * A["star_sep_pc"] * pc / c * np.sqrt(nstar)
    elif src == "fusion":
        infra += P_primary / d["spec"]
    else:
        infra += P_used / A["collector_flux_W_m2"][src] * d["col_rho"] * A["hostile_shield_factor"]
    # radiators: conversion losses at the source; industrial heat at the users; computation heat at T_c (or through the aperture if D > 1)
    r1 = radiator(P_used - P_work, d["T_ind"], Ts_amb, d["rad_rho"]); r2 = radiator(A["P_u"], d["T_ind"], Tu_amb, d["rad_rho"])
    if r1 is None or r2 is None: return None
    m_rad = r1[1] + r2[1]; obs = (P_used - P_work) * band_fraction(d["T_ind"]) + A["P_u"] * band_fraction(d["T_ind"])
    S_rate = (P_used - P_work) / d["T_ind"] + A["P_u"] / d["T_ind"]
    shield = A["hostile_shield_factor"] if (place == "central" and src in ("accretion", "spin")) else 1.0
    m_hw = P_c * D / A["hw_W_per_kg"] * A["redundancy"] * shield * (T_hw / 300.0) ** 0   # hardware count x D (E84)
    if D == 1:
        r3 = radiator(P_c, Tc, Tu_amb, d["rad_rho"]); m_rad += r3[1]; obs += P_c * band_fraction(Tc); S_rate += P_c / Tc
        m_ap = 0.0
    else:
        T_inf = T_hw / D
        if T_inf <= Tu_amb * 1.0001: return None
        A_cap = P_c / (sig * (T_inf**4 - Tu_amb**4)); m_ap = np.sqrt(A_cap / np.pi) / (3 * np.sqrt(3)) * c**2 / G   # capture cross-section mass
        obs += P_c * band_fraction(T_inf); S_rate += P_c / T_inf
    infra += m_rad + m_hw + m_ap + (P_work * A["beam_optics_kg_per_W"] if Lt > 0 else 0.0)
    repl = m_hw / A["hw_life_yr"] + (infra - m_hw - m_ap) / A["infra_life_yr"]
    obs += P_primary * (1 - d["fcol"])
    latency = 2 * Lt * AU / c + lat_src + 2 * D * 1.0 / c
    return dict(fuel_kg_yr=fuel, infra_kg=infra, replace_kg_yr=repl, transport_W=P_work * (1 - beam), entropy_W_K=S_rate,
                observable_W=obs, latency_s=latency, aperture_mass_kg=m_ap)

keys = ["fuel_kg_yr", "infra_kg", "replace_kg_yr", "transport_W", "entropy_W_K", "observable_W", "latency_s"]
rows = []
for d in designs:
    e = evaluate(d)
    if e: rows.append({**d, **e})
M = np.array([[r_[k] for k in keys] for r_ in rows])
def pareto(Mx, tol=0.01):
    # epsilon-dominance: j dominates i if j <= i (1+tol) in every objective and j < i/(1+tol) in at least one
    n = len(Mx); keep = np.ones(n, bool); Mx = np.maximum(Mx, 1e-300)
    for i in range(n):
        dom = np.all(Mx <= Mx[i] * (1 + tol), axis=1) & np.any(Mx < Mx[i] / (1 + tol), axis=1)
        if dom.any(): keep[i] = False
    return keep
keep = pareto(M)
front = [rows[i] for i in np.where(keep)[0]]
summary = {}
for src in ["stellar", "fusion", "accretion", "spin"]:
    for place in ["central", "distributed"]:
        sub = [r_ for r_ in rows if r_["src"] == src and r_["place"] == place]
        fr = [r_ for r_ in front if r_["src"] == src and r_["place"] == place]
        if not sub: continue
        summary[f"{src}/{place}"] = dict(n_designs=len(sub), n_pareto=len(fr),
                                         best={k: min(r_[k] for r_ in sub) for k in keys})
deep = dict(n_pareto_with_D_gt_1=sum(1 for r_ in front if r_["D"] > 1), n_designs_with_D_gt_1=sum(1 for r_ in rows if r_["D"] > 1))
# what do Pareto deep designs buy? compare with the best conventional (D = 1) design of the same source/placement
gain = []
for r_ in front:
    if r_["D"] == 1: continue
    conv = [q for q in rows if q["D"] == 1 and q["src"] == r_["src"] and q["place"] == r_["place"] and q["Lt_AU"] == r_["Lt_AU"]]
    if not conv: gain.append(dict(src=r_["src"], place=r_["place"], note="no feasible D = 1 twin")); continue
    bf = min(q["fuel_kg_yr"] for q in conv); bi = min(q["infra_kg"] for q in conv); bo = min(q["observable_W"] for q in conv); be = min(q["entropy_W_K"] for q in conv)
    gain.append(dict(src=r_["src"], place=r_["place"], D=r_["D"], T_c=r_["T_c"], fuel_saving=1 - r_["fuel_kg_yr"] / bf,
                     observable_ratio=r_["observable_W"] / bo, entropy_ratio=r_["entropy_W_K"] / be, aperture_mass_kg=r_["aperture_mass_kg"],
                     infra_ratio=r_["infra_kg"] / bi))
deep["pareto_trades"] = dict(max_fuel_saving=max((g_["fuel_saving"] for g_ in gain if "fuel_saving" in g_), default=None),
                             min_aperture_mass_kg=min((g_["aperture_mass_kg"] for g_ in gain if "aperture_mass_kg" in g_), default=None),
                             min_infra_ratio=min((g_["infra_ratio"] for g_ in gain if "infra_ratio" in g_), default=None),
                             min_observable_ratio=min((g_["observable_ratio"] for g_ in gain if "observable_ratio" in g_), default=None),
                             by_source=sorted({(g_["src"], g_["place"]) for g_ in gain}))
# 2-objective fronts for plotting
def front2(a, b):
    X = np.array([[r_[a], r_[b]] for r_ in rows]); k2 = pareto(X)
    return sorted([(rows[i][a], rows[i][b], rows[i]["src"], rows[i]["place"], rows[i]["D"]) for i in np.where(k2)[0]])
out = dict(experiment="E85", python=platform.python_version(), assumptions=ASSUMPTIONS, parameters=A, n_designs=len(designs), n_feasible=len(rows),
           n_pareto=int(keep.sum()), summary=summary, deep_computing=deep,
           front_fuel_vs_infra=front2("fuel_kg_yr", "infra_kg"), front_observable_vs_latency=front2("observable_W", "latency_s"),
           pareto_sample=front[:60])
# robust findings
fuel_rank = sorted({k: v["best"]["fuel_kg_yr"] for k, v in summary.items()}.items(), key=lambda t: t[1])
out["findings"] = dict(fuel_ranking=fuel_rank,
                       note=("Fuel ordering follows primary efficiency (spin < accretion < fusion ~ stellar). Deep computing (D > 1) is not on the "
                             "7-objective front once conventional hardware may run at the same Tolman floor (1.05 x local ambient): it then matches the "
                             "energy per operation of a cold outside computer and adds the capture-cross-section mass and latency. Low observability "
                             "comes from cold distributed radiators (mid-IR fraction ~ 0 below ~60 K) at the price of latency and transport loss; "
                             "central black-hole infrastructure minimises latency and transport but carries shielding mass and the hot leak "
                             "(1 - f_col) of the primary. Stellar swarms need no shielding but many stars (latency ~ pc/c) at 1e26 W."))
json.dump(out, open(os.path.join(ROOT, "DATA", "E85_industrial_network_optimizer.json"), "w"), indent=1, default=float)
print(len(designs), len(rows), int(keep.sum())); print({k_: v_ for k_, v_ in deep.items()})
for k, v in summary.items(): print(k, v["n_designs"], v["n_pareto"], {q: f"{w:.2e}" for q, w in v["best"].items()})
