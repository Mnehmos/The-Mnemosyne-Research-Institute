#!/usr/bin/env python3
"""E313 — applications: propulsion (gravity assist), storage, radiation management, environments; C9 table. CP41, VO23 §5.

Pre-registered: CP41_preregistration.md (E313, H41-8).
Gravity assist: full 3-body (Sun, Jupiter, probe) in barycentric coordinates, units AU, yr, M_sun (G = 4π²).
Labels: self-consistent Newtonian 3-body; artificial (probe trajectory) using a natural reservoir (planet orbit);
gravitational channel.
Output: DATA/E313_applications.json
"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp

GN = 4 * math.pi ** 2
AU, YR = 1.495978707e11, 365.25 * 86400
KMS = AU / YR / 1e3                              # 1 AU/yr in km/s
MJ = 9.5458e-4                                   # Jupiter/Sun mass ratio (recalled)
MP = 1e-3 * MJ                                   # probe mass for the accounting test
aJ = 5.2026


def rhs(t, y, m):
    r = y[:9].reshape(3, 3)
    v = y[9:].reshape(3, 3)
    acc = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            if i != j:
                d = r[j] - r[i]
                acc[i] += GN * m[j] * d / np.linalg.norm(d) ** 3
    return np.concatenate([v.ravel(), acc.ravel()])


def energies(y, m):
    r = y[:9].reshape(3, 3)
    v = y[9:].reshape(3, 3)
    KE = 0.5 * m * np.sum(v * v, axis=1)
    U = lambda i, j: -GN * m[i] * m[j] / np.linalg.norm(r[i] - r[j])
    E_probe = KE[2] + U(0, 2)                    # probe: barycentric KE + Sun interaction
    E_rest = KE[0] + KE[1] + U(0, 1)             # Sun + planet (the reservoir)
    E_int = U(1, 2)                              # probe–planet interaction
    return E_probe, E_rest, E_int


def flyby(b_impact, D=0.6):
    m = np.array([1.0, MJ, MP])
    # Sun–Jupiter circular orbit about the barycentre
    vJ = math.sqrt(GN * (1 + MJ) / aJ)
    rS, rJ = np.array([-MJ / (1 + MJ) * aJ, 0, 0]), np.array([aJ / (1 + MJ), 0, 0])
    vS, vJv = np.array([0, -MJ / (1 + MJ) * vJ, 0]), np.array([0, vJ / (1 + MJ), 0])
    # probe: Hohmann (1 AU → aJ) arrival velocity at aphelion, tangential
    v_arr = math.sqrt(GN / aJ) * math.sqrt(2 * 1.0 / (1.0 + aJ))
    vinf = np.array([0, v_arr, 0]) - vJv
    u = vinf / np.linalg.norm(vinf)
    n = np.array([-u[1], u[0], 0])
    rP = rJ - D * u + b_impact * n
    vP = vJv + vinf
    y0 = np.concatenate([rS, rJ, rP, vS, vJv, vP])
    T = 2 * D / np.linalg.norm(vinf)
    sol = solve_ivp(rhs, (0, T), y0, args=(m,), method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
    assert sol.success
    ts = np.linspace(0, T, 40001)
    Y = sol.sol(ts)
    dist = np.linalg.norm(Y[6:9] - Y[3:6], axis=0)
    i = np.argmin(dist)
    rp = dist[i]
    E0 = energies(Y[:, 0], m)
    E1 = energies(Y[:, -1], m)
    dEp = E1[0] - E0[0]
    dEr = E1[1] - E0[1]
    dEi = E1[2] - E0[2]
    closure = abs(dEp + dEr + dEi) / abs(dEp)
    vin = Y[15:18, 0] - Y[12:15, 0]
    vout = Y[15:18, -1] - Y[12:15, -1]
    dv_num = np.linalg.norm(vout - vin)
    vinf_m = 0.5 * (np.linalg.norm(vin) + np.linalg.norm(vout))
    mu = GN * MJ
    dv_pc = 2 * vinf_m / (1 + rp * vinf_m ** 2 / mu)
    vh0 = np.linalg.norm(Y[15:18, 0] - Y[9:12, 0] * 0)       # barycentric speed
    vh1 = np.linalg.norm(Y[15:18, -1])
    return dict(b_AU=b_impact, rp_RJ=rp * AU / 7.1492e7, vinf_kms=vinf_m * KMS, dv_num_kms=dv_num * KMS,
                dv_patched_kms=dv_pc * KMS, rel_dv=abs(dv_num - dv_pc) / dv_pc,
                dspeed_bary_kms=(vh1 - vh0) * KMS, dE_probe=dEp, dE_rest=dEr, dE_int=dEi, closure_rel=closure,
                dE_probe_per_kg_J=dEp / MP * (AU / YR) ** 2)


def main():
    fb = [flyby(b) for b in (0.004, 0.008, 0.02)]
    E313a = all(f["closure_rel"] < 1e-10 for f in fb)
    pc_ok = all(f["rel_dv"] < 0.05 for f in fb)
    g0 = 9.80665
    dv_chem = 450 * g0 * math.log(3.0) / 1e3                 # Isp 450 s, mass ratio 3 (recalled Isp)
    c = 299792458.0
    storage = {  # J/kg; recalled orders unless derived
        "Kerr_rotation_max (derived 0.293c^2)": (1 - 1 / math.sqrt(2)) * c ** 2,
        "accretion_a0 (E309)": 0.0572 * c ** 2, "accretion_a0.998 (E309)": 0.321 * c ** 2,
        "fusion_DT (recalled ~3.4e14)": 3.4e14, "antimatter (2c^2 per kg of fuel incl. matter: c^2)": c ** 2,
        "flywheel_CF (sigma/rho, 2.5GPa/1600)": 2.5e9 / 1600 / 2, "Li_ion (recalled 0.9 MJ/kg)": 0.9e6,
        "pumped_hydro_500m (derived g h)": g0 * 500,
    }
    G = 6.6743e-11
    env = {}
    for R in (1e2, 1e3, 1e5, 6.371e6):
        M = g0 * R * R / G
        env[f"R={R:g}m"] = dict(mass_for_1g_kg=M, density_if_solid_sphere=M / (4 / 3 * math.pi * R ** 3),
                                rotation_rad_s=math.sqrt(g0 / R), rotation_rpm=math.sqrt(g0 / R) * 60 / (2 * math.pi),
                                tidal_grad_over_g_per_m=2 / R)
    advantage = [
        dict(mechanism="gravity assist (planetary flyby)", consistent=True, gravitational=True, distinct=True,
             reason="Δv with zero propellant; the reservoir is the planet's orbit. Already flown (recalled: Voyager, Galileo)."),
        dict(mechanism="accretion onto compact object", consistent=True, gravitational=True, distinct=True,
             reason="5.7–42 % of rest mass converted vs 0.7 % (H burning) or 0.4 % (D–T fusion); needs an existing BH/NS, so not engineerable now."),
        dict(mechanism="Kerr rotational extraction (Penrose/BZ)", consistent=True, gravitational=True, distinct=True,
             reason="0.29 c² per kg of hole is the highest-density storage; astrophysical only."),
        dict(mechanism="GW emitters (rotors, binaries)", consistent=True, gravitational=True, distinct=False,
             reason="lab ≤ 2e-23 W (E308); EM does the same at > 1e40 × the power."),
        dict(mechanism="near-field gravitational coupling", consistent=True, gravitational=True, distinct=False,
             reason="EM coupling delivers 1.8e16 × the power for 1 kg / 1 μC (E310c)."),
        dict(mechanism="radiation-supported shell engines", consistent=True, gravitational=False, distinct=False,
             reason="gravity passive; ≤ 2e-5 W/kg at 2000 K (E311e)."),
        dict(mechanism="scalar–FRW back-reaction engine", consistent=True, gravitational=True, distinct=False,
             reason="no transfer measurable above the seed energy (E306); cosmological only."),
        dict(mechanism="gravitational lensing concentrator", consistent=True, gravitational=True, distinct=True,
             reason="geometric gain with no material optics (E312); needs a solar-mass lens at ≥ 548 AU."),
        dict(mechanism="GW → EM conversion", consistent=True, gravitational=True, distinct=False,
             reason="8e-34 in the lab (E312)."),
        dict(mechanism="mass-based artificial gravity", consistent=True, gravitational=True, distinct=False,
             reason="1 g at R = 100 m needs 1.5e15 kg; rotation does it at 3 rpm."),
    ]
    H41_8 = any(a["consistent"] and a["gravitational"] and a["distinct"] for a in advantage) and E313a
    out = dict(experiment="E313", flybys=fb, E313a=E313a, patched_conic_within_5pct=pc_ok,
               dv_chemical_stage_kms=dv_chem, gw_rocket_thrust_per_watt=1 / c, storage_J_per_kg=storage,
               environments=env, advantage_table=advantage, H41_8=bool(H41_8),
               radiation_management="horizon = perfect absorber at T_H; see E300 numbers (not recomputed)")
    json.dump(out, open("../../DATA/E313_applications.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ("advantage_table",)}, indent=1, default=float))


if __name__ == "__main__":
    main()
