"""
CLAUDE-DNUM E201–E203 — corrected Hawking-power classification, distributed black-hole populations, survival accounting
(PRS19 §7 / VO15 E201–E203). Idealised physics only; NOTHING here implies that artificial black holes can be built.

Formulas (single 2-dof photon-like species, horizon-area blackbody; the E189 convention; recalled):
   P(M) = a/M^2,  a = hbar c^6/(15360 pi G^2);   tau(M) = c^2 M^3/(3 a) = 5120 pi G^2 M^3/(hbar c^4);
   T_H = hbar c^3/(8 pi G M k_B).
Species bracket: at T_H >> 100 GeV all Standard-Model species are emitted; a crude bracket multiplies P by g_eff/2 with
g_eff = 106.75 (greybody differences ignored; Page 1976 / MacGibbon–Webber 1990: recalled, unread).
PRE-REGISTERED:
 E201a  Type III (4e37 W) hole mass = 2.98e-3 kg = 1.371e5 m_P and Type IV (1e46 W) = 1.887e-7 kg = 8.67 m_P (to 0.5 %), both
        ABOVE m_P: the CP31 'sub-Planck' label is withdrawn (erratum E-CP32-3). Lifetimes reported.
 E202a  sympy: N equal holes of total mass M_tot: P_tot = a N^3/M_tot^2.
 E202b  identity: P(m) tau(m) = m c^2/3, hence for ANY individual mass m a population delivering initial power P for an
        individual lifetime tau has M_tot = 3 P tau/c^2 (sympy).
 E202c  reproduces the principal: m = 1e9 kg, Type III => P_i = 3.56e14 W, N = 1.12e23, M_tot = 56.5 Msun, tau = 2665 yr (1 %).
 E202d  at fixed M_tot and a lifetime floor tau_min for every hole, the initial power is maximised by equal masses m(tau_min)
        (convexity; checked on 10^4 random unequal partitions).
 E202e  feeding: the Hawking luminosity exceeds the (electron-scattering) Eddington luminosity of the same hole for
        M < M_Edd = (a Msun / L_Edd,sun)^{1/3} ≈ 4e10 kg (reported) — such holes cannot be fed by spherical accretion of
        ionised gas against their own radiation.
 E203   accounting table (reported, no pass/fail): free energy per unit mass and Landauer bit budgets for stellar fusion,
        accretion (ISCO), rotational extraction, Hawking conversion, and cosmogenesis (zero accessible energy to the parent:
        E190 / E200); entropy produced E/T at the emission temperature; causally accessible baryonic mass within the de Sitter
        event horizon (recalled cosmological parameters).
Output: DATA/E201_203_hawking_civilizations.json
"""
import json, os, math
import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, kB, Msun, yr = 6.674e-11, 2.998e8, 1.0546e-34, 1.380649e-23, 1.989e30, 3.156e7
mP = math.sqrt(hbar * c / G); TP = math.sqrt(hbar * c**5 / G) / kB
a = hbar * c**6 / (15360 * math.pi * G**2)
P = lambda M: a / M**2
tau = lambda M: c**2 * M**3 / (3 * a)
TH = lambda M: hbar * c**3 / (8 * math.pi * G * M * kB)
GeV = 1.160451812e13            # K per GeV
TYPES = {"I": 1e16, "II": 3.8e26, "III": 4e37, "IV": 1e46}


def e201():
    rows = []
    for t, Pt in TYPES.items():
        M = math.sqrt(a / Pt); Msp = M * math.sqrt(106.75 / 2)
        rows.append(dict(type=t, P_W=Pt, M_kg=M, M_over_mP=M / mP, lifetime_s=tau(M), T_H_K=TH(M), T_H_GeV=TH(M) / GeV,
                         T_H_over_T_P=TH(M) / TP, M_species_bracket_kg=Msp, lifetime_species_bracket_s=tau(Msp) / (106.75 / 2),
                         semiclassical_mass_ok=bool(M > 10 * mP), note=("near the Planck regime" if M < 100 * mP else "")))
    return rows


def e202_symbolic():
    N, Mt, a_, m, c_ = sp.symbols("N M_tot a m c", positive=True)
    Ptot = N * a_ / (Mt / N)**2
    ok1 = sp.simplify(Ptot - a_ * N**3 / Mt**2) == 0
    Pm = a_ / m**2; taum = c_**2 * m**3 / (3 * a_)
    ok2 = sp.simplify(Pm * taum - m * c_**2 / 3) == 0
    Pt, ta = sp.symbols("P tau", positive=True)
    mm = sp.solve(sp.Eq(taum, ta), m)[0]; Nn = Pt / Pm.subs(m, mm)
    ok3 = sp.simplify(Nn * mm - 3 * Pt * ta / c_**2) == 0
    return dict(Ptot=bool(ok1), P_tau=bool(ok2), Mtot=bool(ok3))


def population(Pt, tau_s):
    m = (3 * a * tau_s / c**2)**(1 / 3); N = Pt / P(m); Mt = N * m
    LEdd = 1.26e31 * m / Msun
    return dict(P_W=Pt, tau_yr=tau_s / yr, m_kg=m, N=N, M_tot_kg=Mt, M_tot_Msun=Mt / Msun, T_H_GeV=TH(m) / GeV,
                L_H_over_L_Edd=P(m) / LEdd)


def unequal_check(Mt=100.0, mf=1.0, trials=10000, seed=202):
    """Partitions with every m_i >= mf (lifetime floor) and sum m_i = Mt; power ∝ sum 1/m_i^2. Equal-at-floor gives Mt/mf^3."""
    rng = np.random.default_rng(seed)
    Peq = (Mt / mf) / mf**2
    worse = 0; best = 0.0
    for _ in range(trials):
        N = int(rng.integers(1, int(Mt / mf) + 1))
        excess = Mt - N * mf
        ms = mf + excess * rng.dirichlet(np.ones(N))
        Pn = float(np.sum(1 / ms**2)); best = max(best, Pn)
        if Pn > Peq * (1 + 1e-12):
            worse += 1
    return dict(trials=trials, counterexamples=worse, best_over_equal=best / Peq)


if __name__ == "__main__":
    out = dict(experiment="E201_E203")
    out["E201"] = e201()
    for r in out["E201"]:
        print({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    out["E202_symbolic"] = e202_symbolic()
    pr = population(4e37, tau(1e9))
    out["E202_principal"] = dict(P_i=P(1e9), N=4e37 / P(1e9), M_tot_Msun=4e37 / P(1e9) * 1e9 / Msun, tau_yr=tau(1e9) / yr, via_population=pr)
    out["E202_table"] = [population(TYPES[t], ty * yr) for t in ("II", "III", "IV") for ty in (1.0, 1e3, 1e6, 1e10)]
    for r in out["E202_table"]:
        print({k: f"{v:.3g}" for k, v in r.items()})
    out["E202_unequal"] = unequal_check()
    out["E202_M_Edd_kg"] = (a * Msun / 1.26e31)**(1 / 3)
    out["E202_assumptions"] = {
        "construction": "not modelled; no known process forms holes of 1e9 kg (formation energy, compression, assembly unknown)",
        "collection": "neutrinos and gravitons escape most collectors; at T_H ~ GeV the spectrum is gamma rays, leptons, hadron jets",
        "feeding": "below ~4e10 kg each hole is super-Eddington from its own Hawking flux (E202e); feeding needs neutral or "
                   "collimated injection (not modelled); the capture cross-section ~ 27 pi (GM/c^2)^2 ~ 1e-35 m^2 at 1e9 kg",
        "thermal": "waste heat must be radiated at the collector temperature; Landauer cost per bit ∝ T",
        "replacement": "without feeding, M_tot = 3 P tau/c^2 must be rebuilt every tau",
        "interactions": "N ~ 1e23 holes of 1e9 kg: mutual capture / mergers not modelled"}
    # E203 accounting per kg of rest mass
    T_cmb, T_dS = 2.725, 2.2e-30
    bits = lambda E, T: E / (kB * T * math.log(2))
    strategies = [("stellar fusion (H -> He)", 0.007), ("accretion, Schwarzschild ISCO", 0.0572), ("accretion, a = 0.998", 0.321),
                  ("rotational (Penrose) extraction, extremal Kerr", 0.2929), ("Hawking conversion (idealised, all species)", 1.0),
                  ("cosmogenesis (energy accessible to the parent)", 0.0)]
    out["E203_per_kg"] = [dict(strategy=s, efficiency=e, J_per_kg=e * c**2, bits_at_CMB=bits(e * c**2, T_cmb) if e else 0.0,
                               bits_at_T_dS=bits(e * c**2, T_dS) if e else 0.0) for s, e in strategies]
    R_EH = 16.5e9 * 9.4607e15; rho_b = 4.2e-28
    out["E203_accessible_baryons_kg"] = 4 / 3 * math.pi * R_EH**3 * rho_b
    out["E203_notes"] = {
        "time dilation": "changes subjective rate, not the free-energy budget (E189)",
        "entropy": "every strategy produces entropy >= E/T_emit; none resets the parent's entropy; cosmogenesis does not either (E190)",
        "cosmogenesis": "E200: a child is either an ordinary bubble inside the parent (accessible, not a new universe) or causally "
                        "disconnected (no energy or information returns): zero accessible free energy; migration not established",
        "QGC coordination": "QGC CP01–CP03 not available in this repository; quantum-information inheritance not addressed"}
    E = out["E201"]
    v = dict(
        E201a=bool(abs(E[2]["M_kg"] / 2.98e-3 - 1) < 5e-3 and abs(E[2]["M_over_mP"] / 1.371e5 - 1) < 5e-3
                   and abs(E[3]["M_kg"] / 1.887e-7 - 1) < 5e-3 and abs(E[3]["M_over_mP"] / 8.67 - 1) < 5e-3
                   and E[2]["M_over_mP"] > 1 and E[3]["M_over_mP"] > 1),
        E202a=out["E202_symbolic"]["Ptot"], E202b=bool(out["E202_symbolic"]["P_tau"] and out["E202_symbolic"]["Mtot"]),
        E202c=bool(abs(out["E202_principal"]["P_i"] / 3.56e14 - 1) < 0.01 and abs(out["E202_principal"]["N"] / 1.12e23 - 1) < 0.01
                   and abs(out["E202_principal"]["M_tot_Msun"] / 56.5 - 1) < 0.01 and abs(out["E202_principal"]["tau_yr"] / 2665 - 1) < 0.01),
        E202d=bool(out["E202_unequal"]["counterexamples"] == 0),
        E202e_reported=True)
    out["verdict"] = v; print(json.dumps(v), out["E202_principal"], out["E202_M_Edd_kg"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E201_203_hawking_civilizations.json"), "w"), indent=1, default=float)
