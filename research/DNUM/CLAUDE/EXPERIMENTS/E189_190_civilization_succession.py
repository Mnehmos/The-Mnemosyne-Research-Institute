"""
CLAUDE-DNUM E189 / E190 — gravitational civilization longevity; cosmological succession and heat death (PRS18 / VO14 §11–12).

CONTROL PHYSICS ONLY (established gravitational thermodynamics, RECALLED; literature unread in this session):
Hawking 1974/75; Page 1976 (species factors); Bardeen–Press–Teukolsky 1972 (Kerr ISCO); Novikov–Thorne efficiency; Christodoulou
1970 / Penrose 1969 (irreducible mass); Landauer 1961; Bekenstein 1973; Gibbons–Hawking 1977; Sandberg–Armstrong–Ćirković 2017
(aestivation) and Bennett–Brin–Ćirković 2019 (rebuttal). Kardashev scale 1964 (definitional; 'Type IV' is a convention).
Hawking power and lifetime use the photon-like single-species formulas P = hbar c^6/(15360 pi G^2 M^2), t = 5120 pi G^2 M^3/(hbar c^4);
real emission (Page) is larger by an O(1–20) species/greybody factor — every number below inherits that uncertainty.
PRE-REGISTERED (formula reproduction):
 E189a  T_H(1 Msun) = 6.17e-8 K (±1 %); t_evap(1 Msun) = 2.1e67 yr (±5 %, photon-like formula).
 E189b  Kerr ISCO efficiencies 1 - E_isco: a = 0 -> 0.0572, a = 0.998 -> 0.32 (±0.01), a -> 1 -> 0.4226 (±1e-3).
 E189c  maximum rotational extraction 1 - 1/sqrt(2) = 0.2929 for a = 1 (Christodoulou).
 E189d  circular-orbit time dilation dt/dtau at the Schwarzschild ISCO = sqrt(2); diverges as a -> 1 at the prograde ISCO.
 E190a  Gibbons–Hawking temperature for H = 67.7 km/s/Mpc, Omega_L = 0.69: T_dS ~ 2.3e-30 K (±10 %) (de Sitter endpoint value).
Everything else is a reported table, not a pass/fail claim.
Output: DATA/E189_190_civilization_succession.json
"""
import json, os, math
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, kB, Msun, yr = 6.674e-11, 2.998e8, 1.0546e-34, 1.380649e-23, 1.989e30, 3.156e7
T_CMB = 2.725; t_univ = 13.8e9 * yr


def TH(M): return hbar * c**3 / (8 * math.pi * G * M * kB)
def PH(M): return hbar * c**6 / (15360 * math.pi * G**2 * M**2)
def tev(M): return 5120 * math.pi * G**2 * M**3 / (hbar * c**4)


def isco(a):
    Z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3))
    Z2 = math.sqrt(3 * a * a + Z1 * Z1)
    r = 3 + Z2 - math.sqrt((3 - Z1) * (3 + Z1 + 2 * Z2))
    E = (r**1.5 - 2 * r**0.5 + a) / (r**0.75 * math.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    ut = (r**1.5 + a) / (r**0.75 * math.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    return r, 1 - E, ut


def hover(M, gamma):
    """static observer with dt/dtau = gamma: r = 2M/(1 - 1/gamma^2); proper acceleration GM/(r^2 sqrt(1-2GM/(c^2 r)))."""
    Mg = G * M / c**2; r = 2 * Mg / (1 - 1 / gamma**2)
    acc = G * M / r**2 * gamma
    tidal_per_m = 2 * G * M / r**3
    return dict(r_over_rg=r / Mg, accel_m_s2=acc, accel_g=acc / 9.81, tidal_per_m_s2=tidal_per_m)


if __name__ == "__main__":
    out = dict(experiment="E189_E190")
    out["E189_basic"] = dict(T_H_Msun=TH(Msun), t_evap_Msun_yr=tev(Msun) / yr, P_H_Msun_W=PH(Msun),
                             M_T_equals_CMB_kg=hbar * c**3 / (8 * math.pi * G * kB * T_CMB),
                             M_lifetime_equals_age_kg=(t_univ / tev(1.0))**(1 / 3))
    kard = {"I (1e16 W, convention)": 1e16, "II (L_sun 3.8e26 W)": 3.8e26, "III (Milky Way ~4e37 W)": 4e37,
            "IV (extended convention, 1e46 W)": 1e46}
    out["E189_kardashev_hawking"] = [dict(type=k, P_W=P, M_hawking_kg=math.sqrt(hbar * c**6 / (15360 * math.pi * G**2 * P)),
                                          lifetime_s=tev(math.sqrt(hbar * c**6 / (15360 * math.pi * G**2 * P))),
                                          accretion_mass_rate_kg_s_eta0_1=P / (0.1 * c**2)) for k, P in kard.items()]
    out["E189_isco"] = {str(a): dict(r_isco=isco(a)[0], efficiency=isco(a)[1], dt_dtau=isco(a)[2]) for a in (0.0, 0.5, 0.9, 0.998, 0.9999, 0.999999)}
    out["E189_penrose_max"] = 1 - 1 / math.sqrt(2)
    out["E189_landauer"] = [dict(T_K=T, bits_per_J=1 / (kB * T * math.log(2)), label=l) for T, l in
                            ((300, "room"), (T_CMB, "CMB today"), (TH(Msun), "T_H(1 Msun)"), (TH(1e9 * Msun), "T_H(1e9 Msun)"))]
    out["E189_hover"] = [dict(M_msun=m, gamma=gm, **hover(m * Msun, gm)) for m in (10, 4.3e6, 1e9, 1e11) for gm in (2, 10, 100)]
    # E190: succession accounting
    H0 = 67.7e3 / 3.086e22; HL = H0 * math.sqrt(0.69)
    out["E190"] = dict(
        T_dS_K=hbar * HL / (2 * math.pi * kB),
        S_dS_kB=math.pi * c**5 / (G * hbar * HL**2),
        S_BH_bits={str(m): 4 * math.pi * G * (m * Msun)**2 / (hbar * c) / math.log(2) for m in (1, 10, 4.3e6, 1e9)},
        separations=[
            "1 survival of the parent civilization: unaffected by cosmogenesis (the parent universe continues)",
            "2 transfer of physical systems: requires a causal curve parent -> child interior; none exists in any admissible "
            "geometry found (E176/E184: interior re-contact is between child points; parent signals at chi_b need the junction, "
            "obstructed by X30/Lemma W_c)",
            "3 transfer of recoverable information: bounded by the same causal requirement; across a black-hole horizon, "
            "information capacity of the hole ~ S_BH/ln2 bits (Bekenstein–Hawking) — a capacity, not a channel",
            "4 low-entropy initial conditions: expansion dilutes entropy DENSITY; comoving entropy is constant adiabatically and "
            "increases at reheating; no 'reset' follows from expansion (VO14)",
            "5 useful free energy in the child: set by the child's own vacuum energy / reheating, not by the parent",
            "6 clock comparison: no invariant ratio without a causal connection; proper time is defined only along worldlines",
            "7 generalized entropy: GSL in the parent (S_BH + S_outside non-decreasing) holds regardless of the interior"])
    ex = out["E189_isco"]
    out["verdict"] = dict(
        E189a=bool(abs(TH(Msun) / 6.17e-8 - 1) < 0.01 and abs(tev(Msun) / yr / 2.1e67 - 1) < 0.05),
        E189b=bool(abs(ex["0.0"]["efficiency"] - 0.0572) < 1e-3 and abs(ex["0.998"]["efficiency"] - 0.32) < 0.01
                   and abs(isco(1 - 1e-12)[1] - (1 - 1 / math.sqrt(3))) < 1e-3),
        E189c=bool(abs(out["E189_penrose_max"] - 0.2929) < 1e-4),
        E189d=bool(abs(ex["0.0"]["dt_dtau"] - math.sqrt(2)) < 1e-9 and ex["0.999999"]["dt_dtau"] > 10 * ex["0.9"]["dt_dtau"]),
        E190a=bool(abs(out["E190"]["T_dS_K"] / 2.3e-30 - 1) < 0.1))
    print(json.dumps(out, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E189_190_civilization_succession.json"), "w"), indent=1, default=float)
