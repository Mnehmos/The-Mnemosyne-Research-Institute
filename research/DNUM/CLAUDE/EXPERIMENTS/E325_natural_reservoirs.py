#!/usr/bin/env python3
"""E325 — natural gravitational energy reservoirs: recoverable energy vs natural power vs accessible power (CP42, VO24 §4).

Pre-registered: CP42_preregistration.md (E325, H42-2); constraint D2. All astronomical constants are *recalled*; every
accessible-power figure names its coupling and is an order-of-magnitude engineering estimate unless computed here.
Output: DATA/E325_reservoirs.json

Run 2 fix (run 1 kept as INVALID): run 1 put the Eddington luminosity of a 10 M_sun BH in the P_acc column. By the D2
definition that is a natural power (P_nat); no present-day coupling exists, so P_acc = 0. Table-construction error.
"""
import json, math

G, c = 6.6743e-11, 299792458.0
YR = 3.15576e7
MSUN = 1.98847e30
# Earth–Moon
I_E, OM_E, M_E = 8.04e37, 7.2921159e-5, 5.97237e24
M_MOON, A_MOON = 7.342e22, 3.844e8
P_TIDE = 3.7e12


def tidal_rates(P):
    """Angular-momentum bookkeeping: torque T = P/(Ω − n); dL_spin = −T, dL_orb = +T (D2)."""
    Mt = M_E + M_MOON
    n = math.sqrt(G * Mt / A_MOON ** 3)
    T = P / (OM_E - n)
    mu = M_E * M_MOON / Mt
    dadt = 2 * T * math.sqrt(A_MOON) / (mu * math.sqrt(G * Mt))
    dOm = -T / I_E
    dLOD = -2 * math.pi / OM_E ** 2 * dOm                      # s per s
    E_orb_gain = T * n                                         # power into the lunar orbit
    return dict(torque_Nm=T, recession_cm_per_yr=dadt * YR * 100, dLOD_ms_per_century=dLOD * 100 * YR * 1e3,
                power_to_orbit_W=E_orb_gain, dissipated_W=T * (OM_E - n), spin_power_W=T * OM_E)


def main():
    base = tidal_rates(P_TIDE)
    E325a = bool(abs(base["recession_cm_per_yr"] / 3.8 - 1) < 0.3 and abs(base["dLOD_ms_per_century"] / 2.3 - 1) < 0.3)
    extra = {}
    for Px in (1e11, 1e12, 1e13):
        r = tidal_rates(P_TIDE + Px)
        extra[f"Px={Px:.0e}W"] = dict(**r, scale=(P_TIDE + Px) / P_TIDE,
                                       extra_dLOD_after_1e4yr_ms=(r["dLOD_ms_per_century"] - base["dLOD_ms_per_century"]) * 100,
                                       extra_recession_after_1e4yr_m=(r["recession_cm_per_yr"] - base["recession_cm_per_yr"]) * 1e4 / 100)
    E325b = all(abs(v["recession_cm_per_yr"] / base["recession_cm_per_yr"] - v["scale"]) < 1e-9 for v in extra.values())

    # Jupiter / Io electrodynamic tether (D2)
    MJ, RJ, OMJ, CJ = 1.89813e27, 6.9911e7, 1.7585e-4, 0.254
    A_IO, B_IO = 4.217e8, 1.835e-6
    v_cor, v_kep = OMJ * A_IO, math.sqrt(G * MJ / A_IO)
    Efield = (v_cor - v_kep) * B_IO
    edt = dict(v_corotation_kms=v_cor / 1e3, v_kepler_kms=v_kep / 1e3, E_V_per_km=Efield * 1e3,
               P_10km_10A_W=Efield * 1e4 * 10, note="current assumed ≤ 10 A (plasma collection order, recalled); the drag torque spins "
               "the tether up, so the energy comes from Jupiter's rotation")
    E325d = bool(edt["P_10km_10A_W"] <= 1e6)

    E_rot_J = 0.5 * CJ * MJ * RJ ** 2 * OMJ ** 2
    rows = [
        dict(reservoir="Earth rotation", E_rec_J=0.5 * I_E * OM_E ** 2, P_nat_W=P_TIDE, P_acc_W=1e12,
             coupling="ocean tides → barrages / tidal stream (exploitable order 0.1–1 TW, recalled)", cls="practical-now",
             change="each extra TW adds (P/3.7 TW) × 2.4 ms/century to the LOD rate and recession (E325b)"),
        dict(reservoir="Lunar orbit (binding)", E_rec_J=-G * M_E * M_MOON / (2 * A_MOON), P_nat_W=base["power_to_orbit_W"], P_acc_W=0.0,
             coupling="none as a power source (it receives tidal energy); usable as a flyby momentum bank (E320f)", cls="inaccessible",
             change="lowering the Moon reverses the tidal flow"),
        dict(reservoir="Earth heliocentric orbit", E_rec_J=G * MSUN * M_E / (2 * 1.495978707e11), P_nat_W=0.0, P_acc_W=7.2e9,
             coupling="gravity assists: 1e9 kg/yr × 2.3e8 J/kg (E320) delivered as craft kinetic energy", cls="practical-now (transport)",
             change="fraction 8.6e-23 per tonne (E320c); balanced traffic: zero"),
        dict(reservoir="Hydrological cycle in Earth's gravity", E_rec_J=float("nan"), P_nat_W=1e13, P_acc_W=5e11,
             coupling="hydropower (solar-driven; recalled ≈ 0.5 TW average electric)", cls="practical-now",
             change="none on the gravitational source"),
        dict(reservoir="Jupiter rotation", E_rec_J=E_rot_J, P_nat_W=1e14, P_acc_W=edt["P_10km_10A_W"],
             coupling="EDT in the corotating magnetosphere at Io (per 10 km tether, current-limited)", cls="engineering-conceivable",
             change=f"τ = E/P per tether ≈ {E_rot_J / edt['P_10km_10A_W'] / YR:.1e} yr"),
        dict(reservoir="Jupiter heliocentric orbit", E_rec_J=G * MSUN * MJ / (2 * 7.785e11), P_nat_W=0.0, P_acc_W=7.2e9,
             coupling="gravity assists (traffic-limited, as Earth)", cls="practical-now (transport)", change="negligible"),
        dict(reservoir="Io tidal heating (Laplace resonance)", E_rec_J=float("nan"), P_nat_W=1e14, P_acc_W=0.0,
             coupling="geothermal on Io (recalled 1e14 W total); no named present coupling", cls="engineering-conceivable",
             change="resonance pumped by Jupiter's spin"),
        dict(reservoir="Sun gravitational binding", E_rec_J=3 * G * MSUN ** 2 / (5 * 6.957e8), P_nat_W=3.828e26, P_acc_W=0.0,
             coupling="luminosity is nuclear, not contraction; collectors take sunlight, not gravity", cls="inaccessible (as gravity)",
             change="—"),
        dict(reservoir="Crab pulsar rotation", E_rec_J=0.5 * 1e38 * (2 * math.pi / 0.0337) ** 2, P_nat_W=4.5e31, P_acc_W=0.0,
             coupling="none (2 kpc, recalled)", cls="astrophysical-only", change="spin-down ≈ 1e3 yr scale"),
        dict(reservoir="Kerr BH, 10 M_sun, a*=1", E_rec_J=(1 - 1 / math.sqrt(2)) * 10 * MSUN * c ** 2, P_nat_W=1.26e31 * 10,
             P_acc_W=0.0, coupling="none present-day; natural accretion ≤ L_Edd (recalled 1.26e31 W per M_sun); BZ not computed", cls="astrophysical-only",
             change="spin-down by extraction (E309)"),
        dict(reservoir="Sgr A* (4e6 M_sun), a*≤1", E_rec_J=(1 - 1 / math.sqrt(2)) * 4e6 * MSUN * c ** 2, P_nat_W=1e29,
             P_acc_W=0.0, coupling="none (8 kpc)", cls="astrophysical-only", change="—"),
        dict(reservoir="Phobos orbit (decaying)", E_rec_J=G * 6.4171e23 * 1.0659e16 / (2 * 9.376e6), P_nat_W=float("nan"), P_acc_W=0.0,
             coupling="none", cls="inaccessible", change="Phobos falls in ~ 5e7 yr (recalled)"),
    ]
    for r in rows:
        r["tau_yr_at_P_acc"] = (abs(r["E_rec_J"]) / r["P_acc_W"] / YR) if (r["P_acc_W"] and r["E_rec_J"] == r["E_rec_J"]) else None
    big = [r for r in rows if r["E_rec_J"] == r["E_rec_J"] and abs(r["E_rec_J"]) > 1e30]
    H42_2 = bool(all(r["P_acc_W"] <= 1e12 for r in big))
    out = dict(experiment="E325", tidal_base=base, E325a=E325a, extraction=extra, E325b=E325b, jovian_EDT=edt, E325d=E325d,
               reservoirs=rows, E325c=len(rows) >= 10, large_reservoirs=[r["reservoir"] for r in big], H42_2=H42_2)
    json.dump(out, open("../../DATA/E325_reservoirs.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "reservoirs"}, indent=1, default=float))
    for r in rows:
        print(f"{r['reservoir']:40s} E={r['E_rec_J']:.2e} Pnat={r['P_nat_W']:.1e} Pacc={r['P_acc_W']:.1e} {r['cls']}")


if __name__ == "__main__":
    main()
