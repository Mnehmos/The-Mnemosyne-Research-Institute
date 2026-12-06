"""
CLAUDE-DNUM E91 — relativistic computational engineering beyond equilibrium baths (Verification Order 04 item 8).

A  General heat-rejection theorem (no equilibrium assumption). Killing energy E_inf = N E_loc is conserved along any transport;
   heat flows spontaneously only from higher to lower Tolman temperature N T. All heat must finally leave to infinity as radiation
   whose temperature at infinity exceeds T_CMB, or be absorbed by a colder Tolman-temperature sink. Every escaping direction at the
   node is also an arrival direction for blueshifted sky radiation (time reversal), so shielding cannot remove the incoming bath
   without blocking the outgoing path. Hence passive rejection from hardware at lapse 1/D requires T_hw >= D T_sky, for any
   geometry, directional structure or non-equilibrium envelope (conduction or radiation via intermediate layers obeys the same
   N T ordering).
B  Active cooling: an ideal refrigerator lifting heat from T_hw to T_rej >= D T_sky costs W = Q (T_rej/T_hw - 1); energy at infinity
   per erased bit >= k T_sky ln2 (the conventional floor), with real coefficients of performance making deep hardware worse.
C  Preservation: aging per external time for (i) temperature-independent processes (/D), (ii) Arrhenius processes at the passive
   floor T_loc >= D T_amb, (iii) non-suspendable processes at fixed T_loc (biology at 300 K), (iv) cosmic-ray damage (each particle
   blueshifted by D; flux per external time unchanged).
D  Local ambient: the Tolman ceiling D <= T_loc/T_amb uses the ambient radiation at the facility's exterior: CMB (2.7 K), stellar
   environments, and the hot environment of a black-hole industrial hub.
Output: DATA/E91_relativistic_computing_nonequilibrium.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
k, eV, TCMB = 1.380649e-23, 1.602176634e-19, 2.7255
out = dict(experiment="E91", python=platform.python_version())
out["A_theorem"] = ("Passive rejection needs T_hw >= D T_sky in every escaping direction; shielding, directionality or a non-equilibrium "
                    "envelope cannot lower it because heat transport (radiative or conductive, any number of stages) only moves heat down the "
                    "Tolman temperature N T and the final emission to infinity must exceed T_CMB at infinity.")
# B: refrigeration cost per bit at infinity
rows = []
for D in [1, 10, 110, 1e3, 1e4]:
    for T_hw in [4.0, 300.0]:
        T_rej = max(D * TCMB * 1.05, T_hw)
        W_over_Q = max(T_rej / T_hw - 1, 0)
        e_loc = k * T_hw * np.log(2) * (1 + W_over_Q)          # dissipated + work, rejected at T_rej (ideal Carnot)
        e_inf = e_loc / D
        rows.append(dict(D=D, T_hw=T_hw, T_rej=T_rej, carnot_work_per_heat=W_over_Q, energy_at_inf_per_bit_over_kTCMBln2=e_inf / (k * TCMB * np.log(2))))
out["B_refrigeration"] = dict(rows=rows, note="Ideal Carnot; >= 1.05 x floor; equals ~1.05 at any D once refrigeration is needed. Conventional ideal computer at 1.05 T_CMB: 1.05.")
# C: preservation
def arrhenius_ratio(D, Ea_eV, T_amb=TCMB):
    """external-time degradation rate of a deep store at the passive floor vs a conventional store at 1.05 T_amb"""
    Tl = 1.05 * D * T_amb; Tc = 1.05 * T_amb
    x = Ea_eV * eV / k
    return float((-x / Tl + x / Tc - np.log(D)) / np.log(10))     # log10 of the ratio
pres = []
for Ea in [0.01, 0.1, 0.5, 1.0]:
    pres.append(dict(Ea_eV=Ea, log10_ratio_deep_over_conventional={f"D={D:g}": arrhenius_ratio(D, Ea) for D in [2, 10, 110]}))
out["C_preservation"] = dict(
    temperature_independent="deep/conventional = 1/D (radioactive decay, tunnelling): the only intrinsic preservation gain",
    arrhenius=pres,
    arrhenius_note="log10 ratio > 0 means the deep store degrades faster per external time; the passive Tolman floor makes deep storage hotter",
    non_suspendable=dict(T_loc_K=300.0, D_max_passive_CMB=300 / TCMB / 1.05,
                         note="biology at fixed 300 K ages D times slower per external time; passive ceiling ~105 in the CMB; conventional "
                              "alternatives: none at fixed temperature except relativistic motion (gamma); suspension (freezing) is the "
                              "competitor when the process can be suspended"),
    cosmic_rays=dict(energy_per_particle_factor="D", dose_per_external_time_factor="~D", dose_per_local_time_factor="~D^2",
                     example_D100_unshielded_Sv_per_local_yr=0.5 * 100**2,
                     note="0.5 Sv/yr deep-space GCR dose (order of magnitude) x D^2 per local year; shielding must stop D-times harder spectra"))
# D: local ambient ceilings
amb = {"CMB (deep space)": TCMB, "1 AU from a Sun-like star (278.6 K)": 278.6, "black-hole industrial hub (600 K, E85/E89)": 600.0}
out["D_ambient_ceiling_300K"] = {k_: dict(T_amb=v, D_max=300.0 / v) for k_, v in amb.items()}
out["verdict"] = ("No intrinsic computational or thermodynamic advantage beyond the equilibrium model: the Tolman/Killing argument is "
                  "geometry- and equilibrium-independent, refrigeration returns the conventional floor k T_CMB ln2 per bit, Arrhenius "
                  "degradation is worse at depth (the passive floor is hotter), cosmic-ray damage grows ~D per external time. The genuine "
                  "niche is slowing temperature-independent or non-suspendable processes at fixed temperature by D <= T_loc/T_amb (~105 for "
                  "300 K in the CMB; impossible passively beside a 600 K black-hole hub).")
json.dump(out, open(os.path.join(ROOT, "DATA", "E91_relativistic_computing_nonequilibrium.json"), "w"), indent=1, default=float)
for r_ in rows: print(r_)
print(pres); print(out["D_ambient_ceiling_300K"])
