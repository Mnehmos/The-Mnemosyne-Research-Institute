"""
CLAUDE-DNUM E99 — scope audit of the E91 temperature floor; nonequilibrium and horizon channels (Verification Order 05 item 7).

A  Equilibrium / matter-terminated channels (E91's domain): every sky direction ends on matter or the CMB; specific intensity
   I_nu/nu^3 is conserved, so each channel seen locally is a blackbody at T_inf/N. The coldest accessible channel sets the floor:
   passive rejection needs T_hw >= T_cold,inf / N, refrigeration costs >= k T_cold,inf ln 2 per bit at infinity. Directional
   selective radiators choose WHICH channel, not a colder one: with only stars and the CMB, the floor stays T_CMB. (E91 holds here.)
B  Channels terminating at a horizon (outside E91's domain): rays inside the shadow end on the horizon, which emits only Hawking
   radiation (T_H at infinity). The floor becomes T_inf >= T_H = hbar c^3/(8 pi G M k). Capacity of the cold channel
   (E98 C): P <= 108 pi sigma T_inf^4 (GM/c^2)^2, so the bit rate at infinity is at most 108 pi sigma T_inf^3 (GM/c^2)^2/(k ln 2).
   This is a RESERVOIR effect: an enclosure at any radius (N ~ 1) achieves it; time dilation is not needed.
C  Leakage floor: an enclosure of radius R facing the CMB through insulation of effective emissivity e_eff leaks
   e_eff sigma T_CMB^4 4 pi R^2; balance with the sink capacity gives T_inf,min = T_CMB (e_eff R^2/(27 (GM/c^2)^2))^(1/4).
D  Depth limits near a horizon: a light static shell at compactness x needs P/sigma = x/(4(1-x)) (E93), so strength eps gives
   D_static <= sqrt(1 + 4 eps) <= sqrt5 (DEC); circular orbits give D = (1 - 3M/r)^(-1/2) = sqrt2 at the ISCO; hovering by
   photon rocket costs P_inf = m c kappa_eff per kg, -> m c^5/(4GM) near the horizon.
E  Preservation: Arrhenius degradation at the enclosure temperature (reservoir effect) vs time dilation (E91).
Output: DATA/E99_horizon_channels_computing.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
c, G, sig, Msun, kB, hbar = 2.99792458e8, 6.67430e-11, 5.670374419e-8, 1.98892e30, 1.380649e-23, 1.054571817e-34
TCMB = 2.7255
out = dict(experiment="E99", python=platform.python_version())
rg = lambda M: G * M * Msun / c**2
TH = lambda M: hbar * c**3 / (8 * np.pi * G * M * Msun * kB)
out["A_matter_terminated"] = dict(floor="T_hw >= T_cold,inf/N; refrigeration >= k T_cold,inf ln2 per bit",
    examples={"open sky (CMB + stars)": TCMB, "inside a matter shell (cavity)": "wall temperature at infinity", "near a 600 K hub": 600.0},
    verdict="E91 holds for matter- or CMB-terminated channels, directional or not")
rowsB = []
for M in [10, 4e6, 1e9, 1e11]:
    for Tinf in [TCMB, 1.0, 0.1, 0.01]:
        Pmax = 108 * np.pi * sig * Tinf**4 * rg(M)**2
        rowsB.append(dict(M_Msun=M, T_H_K=TH(M), T_inf_K=Tinf, P_sink_max_W=Pmax, bits_per_s_max=Pmax / (kB * Tinf * np.log(2)),
                          energy_per_bit_over_kTCMBln2=Tinf / TCMB))
out["B_horizon_channel"] = dict(rows=rowsB, floor="T_inf >= T_H", note="reservoir effect; available at N ~ 1")
rowsC = []
for M in [4e6, 1e9, 1e11]:
    for e_eff in [1e-3, 1e-6, 1e-9]:
        for RoverRg in [10, 100]:
            rowsC.append(dict(M_Msun=M, e_eff=e_eff, R_over_rg=RoverRg, T_inf_min_K=TCMB * (e_eff * RoverRg**2 / 27)**0.25))
out["C_leak_floor"] = rowsC
rowsD = []
for eps in [1e-9, 1e-3, 0.1, 1.0]:
    rowsD.append(dict(eps=eps, D_static_max=np.sqrt(1 + 4 * eps)))
hover = {f"{M:g}": dict(kappa_m_s2=c**4 / (4 * G * M * Msun), W_per_kg_at_inf=c * c**4 / (4 * G * M * Msun)) for M in [10, 4e6, 1e9, 1e11]}
out["D_depth_limits"] = dict(static_shell=rowsD, ISCO_D=np.sqrt(2.0), hovering_photon_rocket=hover,
    verdict="D >> 1 near a horizon needs active support at ~1e10-1e17 W per kg; static DEC support gives D <= sqrt5")
Ea = 1.0 * 1.602e-19
out["E_preservation"] = dict(Ea_eV=1.0, log10_rate_ratio_vs_300K={f"{T:g} K": float((-Ea / (kB * T) + Ea / (kB * 300.0)) / np.log(10)) for T in [30.0, 3.0, 1.0]},
    note="cryogenic storage against a horizon sink suppresses Arrhenius degradation; this is a reservoir effect, not time dilation (E91: dilation raises external-time degradation)")
out["verdict"] = ("E91's floor is correct for every channel that terminates on matter or radiation in equilibrium, directional or "
                  "selective. It does not extend to channels terminating on a horizon: there the floor is the Hawking temperature, and "
                  "computing below k T_CMB ln 2 per bit is possible in principle with an enclosure around a black hole, at a capacity "
                  "<= 108 pi sigma T^4 (GM/c^2)^2 and a leakage floor set by insulation. The gain comes from the cold reservoir, not "
                  "from gravitational time dilation, which remains without intrinsic advantage.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E99_horizon_channels_computing.json"), "w"), indent=1, default=float)
for r in rowsB: print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items()})
print(rowsC[:4]); print(out["D_depth_limits"])
