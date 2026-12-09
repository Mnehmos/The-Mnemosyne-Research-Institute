#!/usr/bin/env python3
"""E320 — gravity assists as transportation infrastructure (CP42, VO24 §3; adopted from the CP41 proposal).

Pre-registered: CLAUDE/VALIDATION/CP42_preregistration.md (E320, H42-1); constraint D1.
Labels: patched conics with circular coplanar orbits (a), (b), (e), (f); test particle in a Sun + circular-Earth field (d);
artificial use of natural reservoirs (planet orbits); gravitational channel.
All planetary constants are *recalled*.
Output: DATA/E320_transport.json
"""
import json, math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

AU = 1.495978707e11
MU_S = 1.32712440018e20
MU_E, R_E = 3.986004418e14, 6.371e6
MU_M, R_M = 4.282837e13, 3.3895e6
MU_MOON, R_MOON, A_MOON = 4.9048695e12, 1.7374e6, 3.844e8
DAY = 86400.0
T_E, T_M = 365.25636 * DAY, 686.98 * DAY
A_M = 1.5237 * AU
G0 = 9.80665
MU_J = 1.26686534e17
MOONS = {"Io": (5.959916e12, 1.8216e6, 4.217e8), "Europa": (3.202739e12, 1.5608e6, 6.709e8),
         "Ganymede": (9.887834e12, 2.6341e6, 1.0704e9), "Callisto": (7.179289e12, 2.4103e6, 1.8827e9)}


def dmax(mu, rp, vinf):
    return 2 * math.asin(1 / (1 + rp * vinf ** 2 / mu))


def tof_from_periapsis(a, e, nu, mu):
    E = 2 * math.atan(math.sqrt((1 - e) / (1 + e)) * math.tan(nu / 2))
    M = E - e * math.sin(E)
    return M / math.sqrt(mu / a ** 3)


def cycler():
    S = 1 / (1 / T_E - 1 / T_M)
    frac = S / T_E - math.floor(S / T_E)
    nu1 = math.pi * frac                       # transfer angle 2ν1 + 2π equals Earth's advance (mod 2π)

    def geom(e):
        a = (1 + e * math.cos(nu1)) / (1 - e * e) * AU
        return a

    def f(e):
        a = geom(e)
        T = 2 * math.pi * math.sqrt(a ** 3 / MU_S)
        return T + 2 * tof_from_periapsis(a, e, nu1, MU_S) - S
    es = np.linspace(0.01, 0.95, 400)
    fs = [f(e) for e in es]
    roots = [brentq(f, es[i], es[i + 1], xtol=1e-15) for i in range(len(es) - 1) if fs[i] * fs[i + 1] < 0]
    sols = []
    for e in roots:
        a = geom(e)
        p = a * (1 - e * e)
        h = math.sqrt(MU_S * p)
        vr = MU_S / h * e * math.sin(nu1)
        vt = MU_S / h * (1 + e * math.cos(nu1))
        vE = math.sqrt(MU_S / AU)
        vin = np.array([vr, vt - vE])            # arrival at ν = +ν1 (outbound radial motion)
        vout = np.array([-vr, vt - vE])          # required departure at ν = −ν1 (inbound)
        vinf = float(np.linalg.norm(vin))
        dreq = math.acos(float(np.dot(vin, vout)) / vinf ** 2)
        rp = R_E + 200e3
        dm = dmax(MU_E, rp, vinf)
        maint = 2 * vinf * math.sin(max(dreq - dm, 0) / 2)
        Q = a * (1 + e)
        # Mars crossing: speed at r = A_M and v∞ relative to Mars (circular)
        if Q >= A_M:
            cosn = (p / A_M - 1) / e
            nuM = math.acos(max(-1, min(1, cosn)))
            vrM, vtM = MU_S / h * e * math.sin(nuM), MU_S / h * (1 + e * math.cos(nuM))
            vinfM = math.hypot(vrM, vtM - math.sqrt(MU_S / A_M))
            tM = tof_from_periapsis(a, e, nuM, MU_S) + tof_from_periapsis(a, e, nu1, MU_S)   # from Earth departure (ν=−ν1) to Mars
        else:
            vinfM, tM = float("nan"), float("nan")
        sols.append(dict(e=e, a_AU=a / AU, q_AU=a * (1 - e) / AU, Q_AU=Q / AU, period_yr=2 * math.pi * math.sqrt(a ** 3 / MU_S) / T_E,
                         S_yr=S / T_E, nu1_deg=math.degrees(nu1), vinf_E_kms=vinf / 1e3, delta_req_deg=math.degrees(dreq),
                         delta_max_deg=math.degrees(dm), maintenance_dv_kms=maint / 1e3, reaches_mars=bool(Q >= A_M),
                         vinf_M_kms=vinfM / 1e3, earth_to_mars_days=tM / DAY, vin=vin.tolist(), vout=vout.tolist()))
    return sols


def board(mu, r0, vinf):
    return math.sqrt(vinf ** 2 + 2 * mu / r0) - math.sqrt(mu / r0)


def flyby_3body(vin_local, rp_target):
    """Sun fixed at origin, Earth on a circular orbit (prescribed), probe a test particle. Local frame (radial, transverse)
    at Earth when the encounter is centred. Returns the measured turn vs the patched-conic prediction."""
    nE = math.sqrt(MU_S / AU ** 3)
    vEvec = np.array([0.0, math.sqrt(MU_S / AU)])
    vinf = np.array(vin_local)
    v = np.linalg.norm(vinf)
    b = rp_target * math.sqrt(1 + 2 * MU_E / (rp_target * v * v))
    u = vinf / v
    n = np.array([-u[1], u[0]])
    D = 1.0e9                                   # inside Earth's Hill radius (1.5e9 m); run 1 used 3e9 (solar tide moved r_p)
    T = 2 * D / v

    def earth(t):
        th = nE * (t - T / 2)
        return AU * np.array([math.cos(th), math.sin(th)]), math.sqrt(MU_S / AU) * np.array([-math.sin(th), math.cos(th)])
    rE0, vE0 = earth(0.0)
    # rotate the local frame (radial = x̂, transverse = ŷ at t = T/2) back to t = 0
    th0 = -nE * T / 2
    Rm = np.array([[math.cos(th0), -math.sin(th0)], [math.sin(th0), math.cos(th0)]])
    r0 = rE0 + Rm @ (-D * u + b * n)
    v0 = vE0 + Rm @ vinf

    def rhs(t, y):
        r, vv = y[:2], y[2:]
        rE, _ = earth(t)
        d = r - rE
        acc = -MU_S * r / np.linalg.norm(r) ** 3 - MU_E * d / np.linalg.norm(d) ** 3
        return np.concatenate([vv, acc])
    sol = solve_ivp(rhs, (0, T), np.concatenate([r0, v0]), method="DOP853", rtol=1e-12, atol=1e-6, dense_output=True)
    ts = np.linspace(0, T, 200001)
    Y = sol.sol(ts)
    dist = [np.linalg.norm(Y[:2, i] - earth(t)[0]) for i, t in enumerate(ts)]
    i = int(np.argmin(dist))
    rp = dist[i]
    w_in = Y[2:, 0] - earth(0)[1]
    w_out = Y[2:, -1] - earth(T)[1]
    # express both in the rotating local frame to remove the frame rotation over T
    def loc(w, t):
        th = nE * (t - T / 2)
        R = np.array([[math.cos(th), math.sin(th)], [-math.sin(th), math.cos(th)]])
        return R @ w
    # run 1 compared these after rotating into Earth's rotating local frame (bug: patched conics live in the non-rotating
    # Earth-centred frame; the error equalled Earth's orbital advance nE·T ≈ 10.8°). Run 2 compares inertial vectors.
    a_, b_ = w_in, w_out
    turn = math.acos(float(np.dot(a_, b_) / (np.linalg.norm(a_) * np.linalg.norm(b_))))
    vinf_m = 0.5 * (np.linalg.norm(a_) + np.linalg.norm(b_))
    pred = dmax(MU_E, rp, vinf_m)
    return dict(rp_km=rp / 1e3, turn_deg=math.degrees(turn), patched_deg=math.degrees(pred), rel=abs(turn - pred) / pred)


def jovian():
    rows = []
    for name, (mu, R, a) in MOONS.items():
        vm = math.sqrt(MU_J / a)
        for vinf in (2e3, 4e3, 6e3, 8e3):
            d = dmax(mu, R + 100e3, vinf)
            rows.append(dict(moon=name, vinf_kms=vinf / 1e3, delta_deg=math.degrees(d), dv_max_kms=2 * vinf * math.sin(d / 2) / 1e3,
                             v_orbit_kms=vm / 1e3))
    names = list(MOONS)
    hoh = []
    for i in range(3):
        r1, r2 = MOONS[names[i]][2], MOONS[names[i + 1]][2]
        at = 0.5 * (r1 + r2)
        v1, v2 = math.sqrt(MU_J / r1), math.sqrt(MU_J / r2)
        vp, va = math.sqrt(MU_J * (2 / r1 - 1 / at)), math.sqrt(MU_J * (2 / r2 - 1 / at))
        dv = (vp - v1) + (v2 - va)
        vinf1, vinf2 = vp - v1, v2 - va
        # flybys needed if each pass at the departure moon supplies its own max Δv at that v∞
        mu1, R1, _ = MOONS[names[i]]
        dvf = 2 * vinf1 * math.sin(dmax(mu1, R1 + 100e3, vinf1) / 2)
        hoh.append(dict(transfer=f"{names[i]}→{names[i+1]}", dv_hohmann_kms=dv / 1e3, vinf_dep_kms=vinf1 / 1e3, vinf_arr_kms=vinf2 / 1e3,
                        dv_one_flyby_at_vinf_kms=dvf / 1e3, flybys_lower_bound=dv / dvf if dvf > 0 else float("inf"),
                        tof_days=math.pi * math.sqrt(at ** 3 / MU_J) / DAY))
    return rows, hoh


def lunar():
    r0 = R_E + 400e3
    ra = A_MOON
    at = 0.5 * (r0 + ra)
    vapo = math.sqrt(MU_E * (2 / ra - 1 / at))
    vmoon = math.sqrt(MU_E / A_MOON)
    vinf = vmoon - vapo                          # tangential arrival, Moon overtakes the craft
    d = dmax(MU_MOON, R_MOON + 100e3, vinf)
    # geocentric velocity after the flyby: v_moon x̂ + v∞ rotated; the best case rotates v∞ toward +x̂ by d
    vin = np.array([-vinf, 0.0])
    rot = np.array([[math.cos(d), math.sin(d)], [-math.sin(d), math.cos(d)]])
    best = max(np.linalg.norm(np.array([vmoon, 0]) + R @ vin) for R in (rot, rot.T))
    c3 = best ** 2 - 2 * MU_E / A_MOON
    vtli = math.sqrt(MU_E * (2 / r0 - 1 / at)) - math.sqrt(MU_E / r0)
    dv_direct = math.sqrt(max(c3, 0) + 2 * MU_E / r0) - math.sqrt(MU_E / r0) if c3 > 0 else float("nan")
    return dict(vinf_moon_kms=vinf / 1e3, delta_deg=math.degrees(d), v_after_kms=best / 1e3, escape_at_moon_kms=math.sqrt(2 * MU_E / A_MOON) / 1e3,
                C3_km2s2=c3 / 1e6, dv_TLI_kms=vtli / 1e3, dv_direct_same_C3_kms=dv_direct / 1e3,
                dv_saved_kms=(dv_direct - vtli) / 1e3 if c3 > 0 else float("nan"))


def comparison(cyc):
    vinfE, vinfM = cyc["vinf_E_kms"] * 1e3, cyc["vinf_M_kms"] * 1e3
    dv_board_E = board(MU_E, R_E + 400e3, vinfE)
    dv_board_M = board(MU_M, R_M + 300e3, vinfM)
    # chemical Hohmann (circular coplanar): TMI from LEO + MOI into LMO
    at = 0.5 * (AU + A_M)
    vinf_dep = math.sqrt(MU_S * (2 / AU - 1 / at)) - math.sqrt(MU_S / AU)
    vinf_arr = math.sqrt(MU_S / A_M) - math.sqrt(MU_S * (2 / A_M - 1 / at))
    dv_tmi = board(MU_E, R_E + 400e3, vinf_dep)
    dv_moi = board(MU_M, R_M + 300e3, vinf_arr)
    chem = lambda dv: 1 - math.exp(-dv / (450 * G0))
    out = dict(hohmann=dict(dv_TMI_kms=dv_tmi / 1e3, dv_MOI_kms=dv_moi / 1e3, prop_fraction_chem=chem(dv_tmi + dv_moi),
                            tof_days=math.pi * math.sqrt(at ** 3 / MU_S) / DAY),
               cycler_payload=dict(dv_board_LEO_kms=dv_board_E / 1e3, dv_alight_LMO_kms=dv_board_M / 1e3,
                                   prop_fraction_chem=chem(dv_board_E + dv_board_M), habitat_prop_per_cycle_fraction=chem(cyc["maintenance_dv_kms"] * 1e3)),
               electric=dict(Isp_s=3000, dv_kms_recalled=5.7, prop_fraction=1 - math.exp(-5.7e3 / (3000 * G0)),
                             power_system_W_per_kg_recalled=50,
                             note="power and thruster mass add ≈ thrust·v_e/(2·η·α) of dead mass; transfer ≥ 1 yr (recalled order)"))
    return out


def main():
    sols = cycler()
    usable = [s for s in sols if s["reaches_mars"]]
    cyc = min(usable, key=lambda s: s["maintenance_dv_kms"]) if usable else None
    vin = np.array(cyc["vin"])
    # 3-body check of the Earth flyby at r_p = R_E + 200 km with the cycler v∞
    fb = flyby_3body(vin, R_E + 200e3)
    moons, hoh = jovian()
    lun = lunar()
    comp = comparison(cyc)
    # back-reaction: Earth's orbital energy change per tonne of unbalanced traffic receiving the cycler's heliocentric Δε
    E_orb = -MU_S * 5.97237e24 / (2 * AU)
    vE = math.sqrt(MU_S / AU)
    deps = vE * cyc["vinf_E_kms"] * 1e3 * 2 * math.sin(math.radians(min(cyc["delta_req_deg"], cyc["delta_max_deg"])) / 2)
    back = dict(E_orb_J=E_orb, d_eps_per_kg_J=deps, frac_per_tonne=1e3 * deps / abs(E_orb),
                years_to_frac_1em12_at_1e9_t_per_yr=1e-12 * abs(E_orb) / (1e12 * deps),
                momentum_bank="balanced inbound/outbound flows with equal specific Δε and Δh leave the planet's orbit unchanged (exact)")
    E320a = bool(cyc is not None and cyc["delta_req_deg"] > cyc["delta_max_deg"] and cyc["maintenance_dv_kms"] < 1.0)
    E320b = bool(comp["cycler_payload"]["dv_board_LEO_kms"] >= 3.0)
    E320d = bool(fb["rel"] < 0.05)
    out = dict(experiment="E320", cycler_solutions=sols, cycler=cyc, E320a=E320a, E320b=E320b, flyby_3body=fb, E320d=E320d,
               backreaction=back, jovian_moon_flybys=moons, jovian_hohmann=hoh, lunar=lun, comparison=comp,
               H42_1=bool(E320a and E320b and E320d))
    json.dump(out, open("../../DATA/E320_transport.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ("jovian_moon_flybys", "cycler_solutions")}, indent=1, default=float))


if __name__ == "__main__":
    main()
