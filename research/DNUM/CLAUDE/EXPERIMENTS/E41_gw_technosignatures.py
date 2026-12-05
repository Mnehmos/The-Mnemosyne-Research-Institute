"""
CLAUDE-DNUM E41 — Directive 15 item 7: gravitational-wave technosignatures beyond photon-rocket station keeping.
Quadrupole / Newtonian circular orbit of a node m around host M at radius r (as E35-G). A fractional change delta in
the orbital decay rate held for T shifts the GW phase by delta * DeltaPsi_full, DeltaPsi_full = pi * fdot * T^2
(second-order phase of a linear chirp).
A  Mechanisms that change delta, with energy cost per radian:
   (i)   photon rocket: P = delta L_GW c / v;
   (ii)  reaction-mass rocket, exhaust u: P = delta L_GW u / (2 v), mdot = delta L_GW / (u v);
   (iii) node mass change by gas collection (L_GW ∝ m^2, inspiral rate ∝ m): delta = dm/m. Energy ~0 if gas is available,
         but identical to natural accretion onto the node;
   (iv)  one-time eccentricity kick e: energy (1/2) m (e v)^2 (radial impulse). Natural EMRIs are eccentric.
B  Natural perturbations expressed as delta: Type-I migration torque Gamma ~ (m/M)^2 Sigma r^4 Omega^2 / h^2 (order of
   magnitude; Sigma, h ASSUMED), Bondi–Hoyle/dynamical-friction drag F = 4 pi G^2 m^2 rho / v^2 (Coulomb
   log ~ 1) for densities rho (ASSUMED values for a RIAF and a thin AGN disk), and a third-body tidal term (a star of
   mass m3 at distance d3; the secular dephasing is bounded by the ratio of tidal to radiation-reaction acceleration).
C  Thresholds: detection when |delta DeltaPsi_full| >= Psi_det (1 rad, conservative; a source with SNR rho resolves ~1/rho
   rad); attribution when the technological delta exceeds 3x the natural delta (100 % model uncertainty) AND carries a
   time structure (on/off) — the minimum delta for attribution is max(delta_det, 3 delta_env).
Output: DATA/E41_gw_technosignatures.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, yr = 6.67430e-11, 2.99792458e8, 1.98892e30, 3.15576e7
out = dict(experiment="E41", python=platform.python_version())
T = 4 * yr

def system(M, m, r_rg):
    M *= Msun; m *= Msun; r = r_rg * G * M / c**2
    Om = np.sqrt(G * (M + m) / r**3); v = Om * r
    f = Om / np.pi
    LGW = 32 / 5 * G**4 * M**2 * m**2 * (M + m) / (c**5 * r**5)
    Eorb = G * M * m / (2 * r)
    rdot = -LGW * r / Eorb                                 # dr/dt = -(L_GW / E_orb) r
    fdot = -1.5 * f * rdot / r
    return dict(M=M, m=m, r=r, v=v, f=f, LGW=LGW, fdot=fdot, dPsi_full=np.pi * fdot * T**2)

rho_env = {"RIAF (n ~ 1e7 cm^-3 at 10 r_g; assumption)": 1.7e-14,
           "thin AGN disk midplane (rho ~ 1e-5 kg m^-3; assumption)": 1e-5}
A = {}
for M in [1e6, 4.3e6]:
    for m in [10.0, 1e3]:
        for rr in [10.0, 30.0]:
            s = system(M, m, rr)
            d1 = 1 / s["dPsi_full"]
            row = dict(f_GW_Hz=2 * s["f"], dPsi_full_rad=s["dPsi_full"], delta_for_1rad=d1,
                       photon_rocket_W=d1 * s["LGW"] * c / s["v"])
            row["energy_exchange_floor_W"] = d1 * s["LGW"]      # any mechanism must exchange delta*L_GW with the orbit
            row["node_bondi_growth_Msun_yr_RIAF"] = 4 * np.pi * G**2 * s["m"]**2 * 1.7e-14 / s["v"]**3 * yr / Msun
            row["rocket_u0p1c_W"] = d1 * s["LGW"] * 0.1 * c / (2 * s["v"])
            row["rocket_u0p1c_mdot_Msun_yr"] = d1 * s["LGW"] / (0.1 * c * s["v"]) * yr / Msun
            row["mass_change_Msun_for_1rad"] = d1 * m
            row["mass_change_rate_Msun_yr"] = d1 * m / 4
            row["ecc_kick_J_for_e1e-3"] = 0.5 * s["m"] * (1e-3 * s["v"])**2
            # natural deltas
            nat = {}
            for name, rho in rho_env.items():
                F = 4 * np.pi * G**2 * s["m"]**2 * rho / s["v"]**2
                nat[name] = F * s["v"] / s["LGW"]
            # Type-I migration torque (order of magnitude, Tanaka et al. 2002 scaling): Gamma ~ (m/M)^2 Sigma r^4 Om^2 / h^2
            for Sig, hh in [(1e5, 0.01), (1e7, 0.01)]:
                Om = s["v"] / s["r"]
                Gam = (s["m"] / s["M"])**2 * Sig * s["r"]**4 * Om**2 / hh**2
                nat[f"type-I migration, Sigma={Sig:g} kg m^-2, h={hh} (assumption)"] = Gam * Om / s["LGW"]
            for m3, d3pc in [(10.0, 0.01), (1e3, 0.01)]:
                d3 = d3pc * 3.0857e16
                a_tid = G * m3 * Msun * s["r"] / d3**3
                a_rr = s["LGW"] / (s["m"] * s["v"])
                nat[f"third body {m3:g} Msun at {d3pc} pc (bound)"] = a_tid / a_rr
            row["natural_delta"] = nat
            row["natural_dPsi_rad"] = {k: v * s["dPsi_full"] for k, v in nat.items()}
            att = {}
            for k, dn in nat.items():
                if k.startswith("third"): continue
                da = max(d1, 3 * dn)
                att[k] = dict(delta_attr=da, photon_rocket_W=da * s["LGW"] * c / s["v"], attributable=bool(da < 1))
            row["attribution"] = att
            A[f"M={M:g}|m={m:g}|r={rr:g}rg"] = row
out["A"] = A
json.dump(out, open(os.path.join(ROOT, "DATA", "E41_gw_technosignatures.json"), "w"), indent=1, default=float)
for k, v in A.items():
    print(k, f"dPsi={v['dPsi_full_rad']:.3g} d1={v['delta_for_1rad']:.2g} Pph={v['photon_rocket_W']:.2g} dm={v['mass_change_Msun_for_1rad']:.2g}")
    print("   nat dPsi", {kk: f"{vv:.2g}" for kk, vv in v["natural_dPsi_rad"].items()})
    print("   attr", {kk: (f"{vv['delta_attr']:.2g}", f"{vv['photon_rocket_W']:.2g}") for kk, vv in v["attribution"].items()})
