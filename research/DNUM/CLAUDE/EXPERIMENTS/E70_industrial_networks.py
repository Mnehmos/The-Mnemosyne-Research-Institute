"""
CLAUDE-DNUM E70 — Directive 19 item 6: specialised gravitational industrial networks beyond a producer–sink pair.

Key physical point: heat cannot be shipped cheaply (radiance is conserved; a sink hole accepts at most
108 pi sigma T^4 M^2 of heat at temperature T, E69). What a network can ship is WORK (power beams). Specialisation therefore
means: extract work where the reservoir is, consume it (and dissipate) where rejection is cheapest.

Per unit useful work W delivered to consumers, four architectures (a = spin of producer, eta_x = extraction efficiency of
rotational energy into work, eta_l = link efficiency, mu = radiator areal density):
 A  co-located, radiators in the producer's environment T_env,p;
 B  co-located, heat dumped into the producer hole (penalty k(a) on the reservoir, E61; capped by 108 pi sigma T^4 M^2);
 C  work beamed to consumers at a SINK hole (heat into the sink; capped by the sink's 108 pi M_s^2 sigma T^4);
 D  work beamed to consumers in cold space (radiators at T_r against 3–4 K).
Resources tallied: rotational reservoir drawn (J/J), radiator mass (kg/W), link aperture mass, sink capacity, and spin
replenishment by accretion (angular-momentum transport). Output: DATA/E70_industrial_networks.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, sig, yr = 6.67430e-11, 2.99792458e8, 1.98892e30, 5.670374419e-8, 3.15576e7
out = dict(experiment="E70", python=platform.python_version())

def kerr(a):
    rp = 1 + np.sqrt(1 - a * a); OmH = a / (2 * rp); Mirr = np.sqrt(rp / 2); kap = np.sqrt(1 - a * a) / (2 * rp)
    z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    r = 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))
    E = (r**1.5 - 2 * r**0.5 + a) / (r**0.75 * np.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    L = (r * r - 2 * a * r**0.5 + a * a) / (r**0.75 * np.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    return dict(OmH=OmH, Mirr=Mirr, rot_frac=1 - Mirr, k_isotropic=-(1 - 1 / (4 * kap * Mirr)), r_isco=r, E_isco=E, L_isco=L)
K = {f"a={a}": kerr(a) for a in [0.5, 0.9, 0.998]}
out["A_kerr"] = K

# --- B: per-unit-work ledgers
mu = 1.0                                  # kg/m^2
W = 1e26; Tl = 1e9 * yr
rows = {}
for a in [0.9, 0.998]:
    k = K[f"a={a}"]["k_isotropic"]           # reservoir loss per J of isotropic heat into the hole (positive, 10.53 at 0.998)
    for eta_x in [0.5, 0.9]:
        for eta_l in [0.5, 0.9]:
            for Tenv_p, envname in [(4.0, "cold producer site"), (59.3, "central parsec producer"), (300.0, "AGN-sky producer")]:
                Tr, Trp = 300.0, 1000.0               # consumer radiators 300 K; producer-side loss radiators 1000 K
                area = lambda Q, Te, T=Tr: (Q / (sig * (T**4 - Te**4))) if T > Te else np.inf
                # heat budget: all useful work ends as heat at the consumer; conversion losses (1-eta_x)/eta_x at the producer
                loss_p = (1 - eta_x) / eta_x
                A_ = dict(reservoir=1 / eta_x, rad_mass_kg_per_W=mu * (area(1.0, Tenv_p) + area(loss_p, Tenv_p, Trp)), link_loss=0.0)
                B_ = dict(reservoir=1 / eta_x + k * (1 + loss_p), rad_mass_kg_per_W=0.0, link_loss=0.0)
                link_heat = (1 - eta_l) / eta_l           # lost in the link; assume dumped at the producer end
                C_ = dict(reservoir=1 / (eta_x * eta_l), rad_mass_kg_per_W=mu * area(loss_p / eta_l + link_heat, Tenv_p, Trp),
                          sink_heat_per_W=1.0)
                D_ = dict(reservoir=1 / (eta_x * eta_l), rad_mass_kg_per_W=mu * (area(loss_p / eta_l + link_heat, Tenv_p, Trp) + area(1.0, 3.0)))
                rows[f"a={a}|eta_x={eta_x}|eta_l={eta_l}|{envname}"] = dict(A_colocated_space=A_, B_dump_in_producer=B_,
                                                                           C_beam_to_sink=C_, D_beam_to_cold_space=D_)
out["B_ledgers"] = rows
out["B_note"] = ("Radiators at 300 K. In B and C the producer-side conversion losses still need radiators (or a hole sink); "
                 "B removes radiators only by paying k(a) ~ 10.5 J of reservoir per J (a = 0.998). C/D pay 1/eta_l in reservoir "
                 "and link apertures, and help only when the producer site is hot (radiators there impossible or large).")

# --- C: sink capacity of a network hub
C = {}
for Ms in [10, 1e3, 1e6, 4e6, 1e9]:
    rg = G * Ms * Msun / c**2
    for Tr in [30, 300, 3000]:
        cap = 108 * np.pi * sig * Tr**4 * rg**2
        C[f"Ms={Ms:g}|Tr={Tr}"] = dict(cap_W=cap, consumers_of_1e26W=cap / 1e26,
                                      space_radiator_area_for_cap_m2=cap / (sig * (Tr**4 - 3.0**4)))
out["C_sink_hub"] = C
out["C_note"] = "A sink hub accepts what a radiator of area 108 pi r_g^2 accepts; it is a cold sky patch of that area, nothing more."

# --- D: angular-momentum transport and spin replenishment
D = {}
for a in [0.9, 0.998]:
    kk = K[f"a={a}"]
    for lam, lname in [(1.0, "reversible (l = 1/Omega_H)"), (2.0, "BZ-like (Omega_F = Omega_H/2)")]:
        # extraction removes dJ = lam dE/Omega_H; restore J by accreting ISCO matter (spin equilibrium)
        dJ_per_E = lam / kk["OmH"]; dm = dJ_per_E / kk["L_isco"]
        dM_hole = -1 + dm * kk["E_isco"]
        D[f"a={a}|{lname}"] = dict(dJ_per_unit_energy_M=dJ_per_E, rest_mass_accreted_per_unit_extracted=dm,
                                   accretion_luminosity=dm * (1 - kk["E_isco"]), hole_mass_change=dM_hole,
                                   cycle_efficiency=(1 + dm * (1 - kk["E_isco"])) / dm,
                                   area_change_sign=float(np.sign(dM_hole - kk["OmH"] * 0.0)))
out["D_spin_replenishment"] = D

# --- E: reliability / redundancy of a K-producer network (independent outages)
E = {}
for p_out in [1e-3, 1e-2]:
    for Kp in [1, 2, 4, 8]:
        # need at least Kp-1 of Kp producers up (N-1 redundancy) vs all Kp up
        from math import comb
        pN1 = sum(comb(Kp, j) * (1 - p_out)**j * p_out**(Kp - j) for j in range(max(Kp - 1, 1), Kp + 1))
        E[f"p_out={p_out}|K={Kp}"] = dict(P_all_up=(1 - p_out)**Kp, P_at_least_K_minus_1=pN1,
                                          overbuild_for_N_minus_1=Kp / max(Kp - 1, 1))
out["E_reliability"] = E
out["verdict"] = dict(
    reduces=("Specialisation REDUCES total cost only where co-location is physically blocked: hot producer sites (central "
             "parsec, AGN sky), or where the producer reservoir is the binding resource and heat would otherwise be dumped "
             "into it (penalty 10.5 J/J at a = 0.998)."),
    transfers=("In cold environments it TRANSFERS cost: reservoir draw rises by 1/eta_l, link apertures are added, and the "
               "consumer still needs the same radiator area (a sink hub is equivalent to a radiator of area 108 pi r_g^2)."),
    spin_supply=("Rotational energy is a stock; a long-lived producer must re-spin by accretion (~1.5 rest-mass units per "
                 "unit extracted at a = 0.998, reversible; ~3 for BZ-like extraction). Harvesting both the extracted power and "
                 "the accretion luminosity gives a spin-equilibrium cycle efficiency of up to 0.97 (reversible, ideal) or ~0.65 "
                 "(BZ-like) of rest mass at a = 0.998, vs 0.32 for accretion alone. Idealised upper bounds; literature check "
                 "needed (MAD jet efficiencies > 100% are known transiently, recalled)."))
json.dump(out, open(os.path.join(ROOT, "DATA", "E70_industrial_networks.json"), "w"), indent=1, default=float)
for k, v in K.items(): print(k, {q: round(w, 4) for q, w in v.items()})
for k in ["a=0.998|eta_x=0.9|eta_l=0.9|cold producer site", "a=0.998|eta_x=0.9|eta_l=0.9|central parsec producer", "a=0.998|eta_x=0.9|eta_l=0.9|AGN-sky producer"]:
    print(k, {q: {a: (f"{b:.3g}" if isinstance(b, float) else b) for a, b in v.items()} for q, v in rows[k].items()})
for k, v in C.items():
    if "Tr=300" in k: print(k, f'{v["cap_W"]:.3g}', f'{v["consumers_of_1e26W"]:.3g}')
for k, v in D.items(): print(k, {q: (round(w, 4) if isinstance(w, float) else w) for q, w in v.items()})
