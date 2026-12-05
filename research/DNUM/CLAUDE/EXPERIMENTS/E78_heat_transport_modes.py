"""
CLAUDE-DNUM E78 — Directive 20 item 5: heat transport is possible — what are its limits against local radiators?

Task: reject heat P generated at a producer by moving it a distance L to a cold site (radiators at T_r against ~3 K), versus
radiating it locally. Figure of merit: total system mass per watt (steady state), plus the transport energy overhead.
Modes (per unit power):
 R  local radiator:            m/P = mu / (sigma (T^4 - T_env^4))               (mu = areal density, 1 kg/m^2)
 C  material carriers:         inventory = (P/e) * (2L/v) ; propulsion energy per kg ≥ v^2 (accelerate + stop, no
                               recovery, twice per round trip -> 2 * v^2/2 * 2); e = c_p ΔT or latent heat per kg
 H  heat pipe / conductor:     heat pipe axial flux q_max (W/m^2, sonic/entrainment-limited, ammonia/sodium order); mass =
                               rho_pipe * A_cross * L with A_cross = P / q_max; conductor (Cu): P = kappa A ΔT / L
 B  radiative beam:            radiance is conserved: a beam from a source at T carries at most sigma T^4 per unit emitting
                               area into the full hemisphere; collimating it does not reduce the emitting area -> the
                               emitting surface IS a radiator of the same area: no gain over R (étendue)
 W  ship work instead:         generate work at the producer, beam it (efficiency eta_l), dissipate at the cold site: carries
                               P with aperture mass only, but needs the producer's conversion losses rejected locally
Output: DATA/E78_heat_transport_modes.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E78", python=platform.python_version())
sig, AU = 5.670374e-8, 1.495978707e11
mu = 1.0
rad = lambda T, Te=3.0: mu / (sig * (T**4 - Te**4))
A = {}
for Tsrc, Tenv_src in [(300.0, 3.0), (300.0, 59.3), (1000.0, 300.0)]:
    A[f"local_radiator|T={Tsrc}|Tenv={Tenv_src}"] = rad(Tsrc, Tenv_src) if Tsrc > Tenv_src else np.inf
out["A_local_radiator_kg_per_W"] = A
# C: carriers
C = {}
for e_name, e in [("water ΔT=70K", 4186 * 70), ("molten salt ΔT=300K", 1500 * 300), ("phase-change 1 MJ/kg", 1e6),
                  ("chemical-like 10 MJ/kg", 1e7)]:
    for L in [1e3, 1e6, 1e9, AU]:
        for v in [10.0, 1e3, 1e4, 1e5]:
            inv = (1 / e) * (2 * L / v)                 # kg per W
            prop = 2 * v**2 / e                         # J of propulsion per J of heat moved (no recovery)
            C[f"{e_name}|L={L:.3g}|v={v:g}"] = dict(kg_per_W=inv, propulsion_J_per_J=prop,
                                                     beats_300K_radiator=bool(inv < rad(300.0) and prop < 1))
out["C_carriers"] = C
# H: heat pipe and copper
H = {}
for q, name in [(1e6, "heat pipe 1 MW/m^2 (ammonia order)"), (1e8, "heat pipe 100 MW/m^2 (alkali metal order)")]:
    for L in [1e1, 1e3, 1e6]:
        mpipe = 3000 * (1 / q) * L * 0.3            # 30 % solid fraction at 3000 kg/m^3
        H[f"{name}|L={L:g}"] = dict(kg_per_W=mpipe, beats_300K_radiator=bool(mpipe < rad(300.0)))
for L in [1.0, 10.0, 100.0]:
    dT = 100.0; m = 8960 * L**2 / (400 * dT)        # A = P L/(kappa dT) -> m = rho A L
    H[f"copper ΔT=100K|L={L:g}"] = dict(kg_per_W=m, beats_300K_radiator=bool(m < rad(300.0)))
out["H_conduction"] = H
# break-even distances against a 300 K radiator (2.2e-3 kg/W at 1 kg/m^2)
r300 = rad(300.0)
out["break_even"] = dict(
    radiator_300K_kg_per_W=r300,
    carrier_1MJkg_max_round_trip_s=r300 * 1e6,          # inventory 2L/v/e < r300
    heat_pipe_1e8_max_length_m=r300 / (3000 * 0.3 / 1e8),
    copper_100K_max_length_m=np.sqrt(r300 * 400 * 100 / 8960))
out["verdict"] = ("Heat CAN be transported, but per watt every mode's mass grows with distance; break-even with a 300 K, "
                  "1 kg/m^2 radiator is a ~37 min round trip for 1 MJ/kg carriers, ~240 m for high-flux heat pipes and ~0.1 m "
                  "for copper. Radiative beams cannot beat the radiator (étendue). Over AU scales only WORK transport "
                  "(power beams) competes; heat is generated where the work is used.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E78_heat_transport_modes.json"), "w"), indent=1, default=float)
print(out["A_local_radiator_kg_per_W"]); print(out["break_even"])
