"""
CLAUDE-DNUM E49 — Directive 16 items 2 and 7.

Part A: complete energy / angular-momentum / area ledger for radiative emission by an orbiting emitter (a = 0.998, prograde
circular geodesics in and near the ergoregion). Per unit LOCAL emitted energy (emitter frame):
  e_esc, l_esc  Killing energy and angular momentum carried to infinity;  e_cap, l_cap  absorbed by the hole.
  Identity checked: isotropic emission carries total (e, l) = (E_orb, L_orb) (it is the emitter's 4-velocity times energy).
  Hole: dM = e_cap, dJ = l_cap; first law dM - Omega_H dJ = (kappa/8 pi) dA >= 0 must hold photon by photon
  (E - Omega_H L >= 0 for every captured photon; checked numerically).
  Ledger with no double counting:  e_esc = E_orb (rest-mass-energy spent, redshifted)  - e_cap (taken from / given to hole)
                                         - [ (e_esc + e_cap) - E_orb ] (recoil: change of the emitter's orbital Killing energy)
  Beamed emission (10 deg cones, 400 axes) maximises e_esc; the recoil term must then be repaid by propulsion or accepted.
Part B: integrated architecture ledger at matched useful output P_u = 1e26 W for 1 Gyr (ASSUMPTIONS stated inline):
  stellar collector (Sun-like), fusion reactors, accretion onto a hole (efficiency 0.057-0.32), hole spin extraction
  (rotational energy reservoir; mechanism efficiency left as a parameter), with the radiator/sink set identical for all
  (computation cost per bit is set by the sink temperature, which a hole does not lower).
Output: DATA/E49_ledger_and_architectures.json
"""
import json, os, sys, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun, sigSB, kB = 6.67430e-11, 2.99792458e8, 1.98892e30, 5.670374e-8, 1.380649e-23
out = dict(experiment="E49", python=platform.python_version())
a = 0.998; OmH = K.horizon_angular_velocity(a); rng = np.random.default_rng(5)

def ledger(r, dirs):
    beta = K.frame_velocity_circular(r, a)
    E, L, Q, sr, sth = K.local_to_constants(r, np.pi / 2, a, dirs, beta)
    esc, anom = K.classify_escape(r, a, E, L, Q, sr)
    n = len(E)
    cap = ~esc
    return dict(e_esc=E[esc].sum() / n, l_esc=L[esc].sum() / n, e_cap=E[cap].sum() / n, l_cap=L[cap].sum() / n,
                f_esc=esc.mean(), neg_energy_captured_fraction=(cap & (E < 0)).mean(),
                min_first_law_captured=float((E[cap] - OmH * L[cap]).min()) if cap.any() else None,
                anomalous=int(anom.sum()), E_tot=E.sum() / n, L_tot=L.sum() / n)
A = {}
for r in [K.r_isco(a), 1.4, 1.7, 1.95]:
    Eo, Lo = K.circular_E_L(r, a)
    iso = ledger(r, K.isotropic_dirs(200000, rng))
    iso["E_orb"], iso["L_orb"] = Eo, Lo
    iso["identity_err_E"] = abs(iso["E_tot"] - Eo); iso["identity_err_L"] = abs(iso["L_tot"] - Lo)
    iso["hole_dM_minus_OmegaH_dJ"] = iso["e_cap"] - OmH * iso["l_cap"]
    iso["ledger_rest"] = Eo; iso["ledger_hole"] = -iso["e_cap"]; iso["ledger_recoil"] = -((iso["e_esc"] + iso["e_cap"]) - Eo)
    # beamed: 10 deg cones
    best = None
    axes = K.isotropic_dirs(400, rng)
    for ax in axes:
        d = K.cone_dirs(3000, ax, np.deg2rad(10), rng)
        lb = ledger(r, d)
        if best is None or lb["e_esc"] > best["e_esc"]:
            best = dict(lb, axis=list(ax))
    best["ledger_rest"] = Eo; best["ledger_hole"] = -best["e_cap"]
    best["ledger_recoil"] = -((best["e_esc"] + best["e_cap"]) - Eo)
    best["hole_dM_minus_OmegaH_dJ"] = best["e_cap"] - OmH * best["l_cap"]
    # most negative energy delivered to the hole (Penrose-type beaming)
    worst = None
    for ax in axes:
        d = K.cone_dirs(3000, ax, np.deg2rad(10), rng)
        lb = ledger(r, d)
        if worst is None or lb["e_cap"] < worst["e_cap"]:
            worst = dict(lb, axis=list(ax))
    worst["hole_dM_minus_OmegaH_dJ"] = worst["e_cap"] - OmH * worst["l_cap"]
    A[f"r={r:.4f}"] = dict(isotropic=iso, beamed_max_escape=best, beamed_max_extraction=worst)
out["A_ledger"] = A
out["A_Omega_H"] = OmH

# ---------------- Part B
yr = 3.15576e7; Pu = 1e26; T = 1e9 * yr; Ereq = Pu * T
Mrot = lambda M, a_: (1 - K.irreducible_mass(a_)) * M * c**2
B = dict(required_energy_J=Ereq)
B["fusion_H_to_He"] = dict(fuel_mass_kg=Ereq / (0.007 * c**2), note="0.7 % mass-energy; reactor and confinement mass not costed")
B["stellar_collector_Sun"] = dict(fuel_mass_kg=0.0, fraction_of_L_needed=Pu / 3.828e26,
                                  note="star burns its own fuel; collector area at 1 AU for 26 % of L: ~0.26 x 4 pi AU^2")
B["stellar_collector_Sun"]["collector_area_m2"] = Pu / 3.828e26 * 4 * np.pi * 1.496e11**2
for eta, lab in [(0.057, "accretion_a0"), (0.155, "accretion_a0.9"), (0.32, "accretion_a0.998")]:
    B[lab] = dict(efficiency=eta, fuel_mass_kg=Ereq / (eta * c**2), fuel_mass_Mearth=Ereq / (eta * c**2) / 5.972e24,
                  note="fuel must be delivered: transport cost not included; luminosity also heats the infrastructure")
for M, a_ in [(10 * Msun, 0.9), (10 * Msun, 0.998), (4.15e6 * Msun, 0.9)]:
    Er = Mrot(M, a_)
    B[f"spin_reservoir_M={M / Msun:.3g}Msun_a={a_}"] = dict(rotational_energy_J=Er, lifetime_at_Pu_Gyr=Er / Pu / yr / 1e9,
                                                            note="requires an extraction mechanism (BZ needs plasma + field; radiative Penrose per Part A)")
# radiator: identical for all; sink at 300 K vs 30 K
for Ts in [300.0, 30.0]:
    B[f"radiator_Ts={Ts:g}K"] = dict(area_m2=Pu / (sigSB * Ts**4), bits_per_J_at_1000x_Landauer=1 / (1000 * kB * Ts * np.log(2)))
out["B_architectures"] = B
out["B_notes"] = ("Matched output and lifecycle; component costs not optimised in isolation. The hole changes the fuel "
                  "ledger (no fuel for spin extraction; 8-46x fusion efficiency for accretion) but not the entropy ledger: "
                  "the sink temperature, hence bits per joule, is set by the radiator, not by the hole.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E49_ledger_and_architectures.json"), "w"), indent=1, default=float)
for k, v in A.items():
    for kk, vv in v.items():
        print(k, kk, {x: (round(y, 4) if isinstance(y, float) else y) for x, y in vv.items() if x not in ("axis",)})
print(json.dumps(B, indent=0, default=float)[:2000])
