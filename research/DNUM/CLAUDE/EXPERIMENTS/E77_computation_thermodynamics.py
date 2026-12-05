"""
CLAUDE-DNUM E77 — Directive 20 item 7: when does cooling a computer pay, given the Landauer–Carnot theorem (E71)?

Wall cost per operation delivered at rejection temperature T_r for logic at T_c <= T_r, refrigerator at fraction f of Carnot:
   W(T_c) = E_op(T_c) * [1 + (T_r/T_c - 1)/f].
E71 theorem: for E_op = n_bits k T_c ln2 (Landauer floor), W >= n_bits k T_r ln2 for any T_c: cooling never helps the floor.
Hardware laws (illustrative, scaling only):
  L1  barrier-limited reliable bit:  E_op = k T_c ln(1/p_err)        (∝ T: cooling cannot help, as the floor)
  L2  CMOS-like voltage scaling:     E_op = E_300 (T_c/300)^2 + E_floor   (subthreshold swing ∝ T, so V_min ∝ T)
  L3  superconducting logic below T_sc: E_op = E_sc (constant) for T_c < T_sc, else L2       (step advantage)
  L4  wire resistance: E_op = E_300 [0.5 + 0.5 rho(T_c)/rho(300)], rho(T)/rho(300) = max(0.01, T/300)   (Cu-like, residual 1 %)
Throughput per radiator mass: P_reject = sigma T_r^4 A, ops/s = P_reject / W.
Gravitational redshift: logic at redshift factor D (local rate x, energy E_loc per op). Seen from infinity: energy E_loc/D per
op, rejection temperature T_r/D, op rate x/D. The Landauer cost at infinity, k (T_r/D) ln2 per bit, equals the local cost
redshifted: geometry relabels the cold reservoir, it does not create one.
Output: DATA/E77_computation_thermodynamics.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E77", python=platform.python_version())
k = 1.380649e-23; ln2 = np.log(2); sig = 5.670374e-8
E300 = 1e-17            # J/op at 300 K (illustrative modern logic + wires, order of magnitude)
laws = {
    "L1_barrier": lambda T: k * T * np.log(1e20),
    "L2_cmos": lambda T: E300 * (T / 300)**2 + 1e-21,
    "L3_superconducting_4K": lambda T: (1e-20 if T < 9.0 else E300 * (T / 300)**2 + 1e-21),
    "L4_wires": lambda T: E300 * (0.5 + 0.5 * max(0.01, T / 300)),
}
Tc = np.geomspace(1.0, 300.0, 400)
A = {}
for Tr in [300.0, 30.0]:
    for f in [0.1, 0.3, 1.0]:
        for name, E in laws.items():
            W = np.array([E(t) * (1 + (Tr / t - 1) / f) if t <= Tr else np.nan for t in Tc])
            i = int(np.nanargmin(W)); W_noref = E(Tr)
            A[f"Tr={Tr:g}|f={f}|{name}"] = dict(T_opt=float(Tc[i]), W_opt=float(W[i]), W_at_Tr=float(W_noref),
                                                 gain=float(W_noref / W[i]), cooling_pays=bool(W[i] < 0.999 * W_noref))
out["A_wall_cost"] = A
# throughput per radiator area (W m^-2 -> ops s^-1 m^-2)
out["B_throughput_per_m2"] = {f"Tr={Tr:g}|{name}": dict(ops_per_s_m2=sig * Tr**4 / A[f"Tr={Tr:g}|f=0.3|{name}"]["W_opt"],
                                                         landauer_ceiling_bits_per_s_m2=sig * Tr**4 / (k * Tr * ln2))
                              for Tr in [300.0, 30.0] for name in laws}
# redshift consistency
C = {}
for D in [1.0, 10.0, 1e3]:
    Tloc = 300.0; E_loc = k * Tloc * ln2
    C[f"D={D:g}"] = dict(energy_per_bit_at_inf=E_loc / D, landauer_at_inf=k * (Tloc / D) * ln2,
                         rate_factor_seen_from_inf=1 / D, consistent=bool(np.isclose(E_loc / D, k * (Tloc / D) * ln2)))
out["C_redshift"] = C
out["D_functional"] = {
    "reduced_error_rates": "barrier-limited (L1): energy per reliable bit ∝ T -> refrigeration gives no net energy gain; it can still raise density/reliability per device",
    "superconductivity": "step change (L3): pays whenever E_sc (T_r/T_c)/f < E_op(T_r); large gain for 4 K logic even at f = 0.1",
    "resistance": "L4: at most 2x before refrigeration (half the energy assumed non-resistive); after refrigeration at f <= 1 it does not pay at T_r = 300 or 30 K",
    "quantum_coherence": "enabling, not an energy-per-op effect: some algorithms are unavailable without it; not costed",
    "degradation": "Arrhenius wear-out ∝ exp(-Ea/kT): lifetime gain is large but is a capital, not an energy, term; not costed",
    "reversible_computation": "avoids the Landauer term altogether; cooling then only matters through L2-L4 losses"}
out["verdict"] = ("Landauer–Carnot fixes the FLOOR at k T_r ln2 per erased bit. Cooling pays only when hardware energy per op falls "
                  "faster than T_c (CMOS-like ∝ T², superconducting steps). A cold environment (low T_r) lowers every curve; "
                  "a gravitational potential only relabels T_r.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E77_computation_thermodynamics.json"), "w"), indent=1, default=float)
for k_, v in A.items():
    if "f=0.3" in k_: print(k_, {q: (f"{w:.3g}" if isinstance(w, float) else w) for q, w in v.items()})
print(C)
