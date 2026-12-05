"""
CLAUDE-DNUM E65 — Directive 18 item 8: orbital domains, placement cost and environmental disturbances (extends E55).

A  Domains of prograde circular equatorial Kerr orbits: stable (r >= r_isco), bound-unstable (r_mb < r < r_isco, E < 1),
   UNBOUND-unstable (r_ph < r < r_mb, E > 1: a perturbation can send the station to infinity). Clock ratio D ranges per
   domain; E55 lifecycle D_max values above D_mb are flagged as outside the bound domain.
B  Placement from rest at infinity by photon rocket: at radius r the station arrives on a geodesic with E = 1 and the best
   admissible L (no turning point above r), then burns to the circular 4-velocity. Mass ratio = exp(rapidity) =
   γ_rel (1 + v_rel), γ_rel = −u_in·u_circ. Also the energy (1 − E) m c² that must be disposed of (bound orbits) or supplied.
C  Disturbances at Sgr A* scale (4e6 Msun) for a 1e6 kg station, A/m = 1e-4–1e-2 m²/kg: plasma drag a = (A/m) n m_p v_rel²
   (v_rel = 0.1 c, n = 1e5–1e8 cm⁻³, ASSUMED); GW orbital decay time (Peters quadrupole, circular); thermal equilibrium
   temperature under the accretion flow's luminosity (Sgr A* L ≈ 1e29 W, recalled; bright AGN 1e38 W).
D  Matched-budget comparison for a 1e3 kg payload kept at clock ratio D: passive ISCO, bound-unstable orbit, relativistic
   flight (photon rocket, round trip (2γ)^4), layered cavity (E59 bound, 1 m core), cryopreservation (no dilation).
Output: DATA/E65_orbit_domains_placement.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import minimize_scalar
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E65", python=platform.python_version())
G, c, Msun, mp, sig, yr = 6.674e-11, 2.998e8, 1.989e30, 1.6726e-27, 5.670374e-8, 3.156e7

def g_eq(r, a):
    return np.array([[-(1 - 2 / r), -2 * a / r], [-2 * a / r, r * r + a * a + 2 * a * a / r]]), r * r / (r * r - 2 * r + a * a)
def circ(r, a):
    Om = 1 / (r**1.5 + a); g, _ = g_eq(r, a)
    ut = 1 / np.sqrt(-(g[0, 0] + 2 * g[0, 1] * Om + g[1, 1] * Om**2)); u = np.array([ut, ut * Om])
    E = -(g[0] @ u); L = g[1] @ u
    return ut, E, L, u
def r_isco(a):
    z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); z2 = np.sqrt(3 * a * a + z1 * z1)
    return 3 + z2 - np.sqrt((3 - z1) * (3 + z1 + 2 * z2))
def r_mb(a): return 2 - a + 2 * np.sqrt(1 - a)
def r_ph(a): return 2 * (1 + np.cos(2 / 3 * np.arccos(-a)))
def Rpot(rr, E, L, a): return (E * (rr * rr + a * a) - a * L)**2 - (rr * rr - 2 * rr + a * a) * (rr * rr + (L - a * E)**2)

A = {}
for a in [0.0, 0.9, 0.998]:
    A[f"a={a}"] = dict(r_ph=r_ph(a), r_mb=r_mb(a), r_isco=r_isco(a), D_isco=circ(r_isco(a), a)[0],
                       D_mb=circ(r_mb(a) * (1 + 1e-9), a)[0],
                       domains="stable: D <= D_isco; bound-unstable: D_isco < D < D_mb; unbound-unstable: D > D_mb (E > 1)")
e55 = json.load(open(os.path.join(ROOT, "DATA", "E55_nonlinear_orbit_control.json")))["D_lifecycle"]
flags = {}
for k, v in e55.items():
    spin = k.split("|")[0]; Dmb = A[spin]["D_mb"]
    flags[k] = dict(D_max_E55=v["D_max_unstable_orbit"], D_mb=Dmb, D_max_bound_domain=min(v["D_max_unstable_orbit"], Dmb),
                    outside_bound_domain=bool(v["D_max_unstable_orbit"] > Dmb))
A["E55_domain_flags"] = flags
out["A_domains"] = A
print({k: {q: round(w, 3) for q, w in v.items() if isinstance(w, float)} for k, v in A.items() if k.startswith("a=")})
print(sum(f["outside_bound_domain"] for f in flags.values()), "of", len(flags), "E55 D_max entries lie outside the bound domain")

def placement(r, a):
    ut, Ec, Lc, uc = circ(r, a); g, grr = g_eq(r, a)
    def gam(Li):
        if not np.all(Rpot(np.geomspace(r * (1 + 1e-6), 1e4, 3000), 1.0, Li, a) > 0): return 1e9
        det = g[0, 1]**2 - g[0, 0] * g[1, 1]
        uin_t = (g[1, 1] * 1.0 + g[0, 1] * Li) / det; uin_p = -(g[0, 1] * 1.0 + g[0, 0] * Li) / det
        return -((g @ np.array([uin_t, uin_p])) @ uc)
    Ls = np.linspace(-8, 8, 1601); vals = [gam(Li) for Li in Ls]; i = int(np.argmin(vals))
    res = minimize_scalar(gam, bounds=(Ls[max(i - 1, 0)], Ls[min(i + 1, 1600)]), method="bounded")
    gr = res.fun; v = np.sqrt(1 - 1 / gr**2)
    return dict(r=r, D=ut, E=Ec, gamma_rel=gr, mass_ratio=gr * (1 + v), L_in=res.x, energy_to_dispose_mc2=1 - Ec)
B = {}
for a in [0.0, 0.9, 0.998]:
    for lab, r in [("isco", r_isco(a)), ("mid bound-unstable", 0.5 * (r_isco(a) + r_mb(a))), ("near r_mb", r_mb(a) * 1.001)]:
        B[f"a={a}|{lab}"] = placement(r, a)
        print(a, lab, {q: round(w, 4) for q, w in B[f"a={a}|{lab}"].items()})
out["B_placement"] = B

M = 4e6 * Msun; rg = G * M / c**2; Cd = {}
for Am in [1e-4, 1e-2]:
    for n in [1e5, 1e8]:
        adrag = Am * n * 1e6 * mp * (0.1 * c)**2
        Cd[f"A/m={Am:g}|n={n:g}"] = dict(a_drag_m_s2=adrag, dv_per_proper_yr_km_s=adrag * yr / 1e3)
for m_st in [1e6, 1e12]:
    r = 2.0 * rg
    tgw = (5 / 256) * (G * M)**2 * 1.0 * r**4 / (c**5 * G * m_st * G * M) * c**0 if False else (5 / 256) * c**5 * r**4 / (G**3 * M * m_st * (M + m_st))
    Cd[f"GW_decay_time_yr|m={m_st:g}kg|r=2rg"] = tgw / yr
for L, lab in [(1e29, "Sgr A*"), (1e38, "bright AGN")]:
    for rr in [1.24, 2.0, 6.0]:
        F = L / (4 * np.pi * (rr * rg)**2)
        Cd[f"T_eq_K|{lab}|r={rr}rg"] = (F / (4 * sig))**0.25
out["C_disturbances"] = Cd
for k, v in Cd.items(): print(k, v)

Rc_core = 1.0; D = {}
for Dt in [2, 10.8, 40]:
    D[f"D={Dt}"] = dict(
        flight_round_trip_mass_ratio=(2 * Dt)**4,
        cavity_min_mass_Msun_causal=((2 / 3) * Rc_core / 2) * (Dt * np.sqrt(1 / 3)) * c**2 / G / Msun,
        passive_orbit="a=0.998 ISCO gives 10.8 with placement mass ratio %.2f" % B["a=0.998|isco"]["mass_ratio"],
        bound_unstable="a=0.998 up to D_mb = %.1f (station-keeping, E55)" % A["a=0.998"]["D_mb"])
out["D_matched_budget"] = D
json.dump(out, open(os.path.join(ROOT, "DATA", "E65_orbit_domains_placement.json"), "w"), indent=1, default=float)
