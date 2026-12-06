"""
CLAUDE-DNUM E84 — audit of PR03.3 matched-throughput gravitational computing with complete energy and entropy accounting.

Static facility at lapse 1/D (redshift factor D relative to infinity). n identical nodes, F ops per local second, local power P.
  Scaling (PR03): F_inf = n F / D ; lossless escaping power P_inf = n P / D^2 ; matched throughput n = D n1 -> P_inf = n1 P / D.
Complete accounting checked here:
  1  Energy supply from infinity is blueshifted: delivering local power nP costs nP/D^2 at infinity (same as the escaping power).
  2  Entropy per operation: local energy e_loc = kappa k T_loc ln2 per irreversible bit; at infinity e_inf = e_loc/D at temperature
     T_inf = T_loc/D (Tolman) -> entropy per operation e_inf/T_inf = e_loc/T_loc is invariant.
  3  Cosmic background: in equilibrium the CMB appears at D T_CMB locally (Tolman), so a passive local radiator needs T_loc > D T_CMB;
     refrigeration below that costs at least the Carnot work, so the minimum energy at infinity per bit is k T_CMB ln2 for any D.
  4  Radiating aperture: everything leaving the facility crosses the exterior capture cross-section, so L_inf <= sigma T_inf^4 * 27 pi (GM/c^2)^2
     at best (a Schwarzschild exterior with a photon sphere); this sets a minimum ADM mass. Compare with a cold sheet radiator outside.
  5  Hardware, replacement and communications: hardware x D; replacements per external time unchanged (local lifetime dilated by D);
     per-channel I/O rate / D, so D parallel channels for matched I/O.
Output: DATA/E84_matched_throughput_audit.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E84", python=platform.python_version())
k_B, sig, c, G, Msun, TCMB, yr = 1.380649e-23, 5.670374419e-8, 2.99792458e8, 6.67430e-11, 1.98892e30, 2.7255, 3.15576e7

# 1-2: PR03 widget scaling and invariants
rows = []
for D in [1, 10, 1e2, 1e3, 1e4, 1e6]:
    n = D
    T_loc = 300.0; T_loc_min = D * TCMB
    rows.append(dict(D=D, hardware=n, local_power=n, escaping_power=n / D**2, input_power_at_infinity=n / D**2, ext_throughput=n / D,
                     central_delay=D, T_inf_for_300K_hardware=T_loc / D, T_loc_min_K=T_loc_min,
                     hardware_300K_possible=bool(T_loc > T_loc_min), entropy_per_op_ratio=1.0,
                     min_energy_at_inf_per_bit_over_kTCMBln2=1.0))
out["scaling_table"] = rows
out["PR03_widget_D1e3"] = dict(hardware=1e3, local_power=1e3, escaping=1e-3, delay=1e3, confirmed=True)
out["material_limit"] = dict(note="passive rejection needs T_loc > D T_CMB",
                             D_max_for_T_loc={f"{T}K": T / TCMB for T in [300, 1000, 2000, 3500]})

# 4: aperture / mass comparison for a matched computing load
def compare(P0=1e26, T_out=300.0, sigma_sheet=1.0):
    """Conventional: P0 dissipated at T_out outside (sheet radiator). Deep facility: same local hardware/temperature T_out at depth D,
    matched throughput -> L_inf = P0 / D at T_inf = T_out / D (requires T_inf > T_CMB). Cold conventional comparator at T_inf."""
    res = []
    A_conv = P0 / (sig * (T_out**4 - TCMB**4)); M_conv = sigma_sheet * A_conv
    for D in [1, 3, 10, 30, 100]:
        Tinf = T_out / D
        if Tinf <= TCMB * 1.0001: res.append(dict(D=D, feasible=False, reason="T_inf <= T_CMB")); continue
        Linf = P0 / D; flux = sig * (Tinf**4 - TCMB**4)
        A_cap = Linf / flux                                 # apparent emitting area needed at infinity
        b = np.sqrt(A_cap / np.pi); M_req = b / (3 * np.sqrt(3)) * c**2 / G   # b_crit = 3 sqrt3 GM/c^2 (Schwarzschild exterior)
        M_cold_sheet = sigma_sheet * A_cap                  # same L_inf at T_inf from an outside cold radiator (same Landauer cost)
        res.append(dict(D=D, feasible=True, T_inf=Tinf, L_inf=Linf, A_required_m2=A_cap, M_ADM_min_kg=M_req, M_ADM_min_Msun=M_req / Msun,
                        cold_sheet_radiator_kg=M_cold_sheet, mass_ratio_deep_over_sheet=M_req / M_cold_sheet,
                        conventional_300K_sheet_kg=M_conv))
    return res
out["aperture_comparison"] = dict(P0_W=1e26, T_hardware_K=300.0, sheet_kg_m2=1.0, rows=compare())
# small facility example (Earth-scale computing load)
out["aperture_small_load"] = dict(P0_W=1e13, rows=compare(P0=1e13))
out["crossover_area_m2"] = (c**2 / (G * 1.0 * np.sqrt(27 * np.pi)))**2   # sigma_a A = sqrt(A/(27 pi)) c^2/G
out["verdict"] = ("PR03.3 scaling confirmed (n F/D, n P/D^2, n ∝ D, P_inf ∝ 1/D). It does not survive complete accounting as an advantage: "
                  "(i) energy beamed in from infinity is blueshifted symmetrically, so input power at infinity equals escaping power; "
                  "(ii) entropy per operation is invariant (T and energy redshift together) - the deep facility is thermodynamically a "
                  "computer at T_inf = T_loc/D; (iii) the CMB is blueshifted to D T_CMB locally, so D <= T_loc/T_CMB (D <= 110 for 300 K "
                  "hardware, <= 1300 at 3500 K) and the minimum cost per bit at infinity is k T_CMB ln2 as for any computer; (iv) the escaping "
                  "luminosity must pass the exterior capture cross-section, which for a 1e26 W load at D = 3-100 requires an ADM mass of 2e8-6e10 M_sun "
                  "- 2e11-6e13 times the mass of an equivalent cold sheet radiator outside (1 kg/m^2). Piping heat to an exterior radiator "
                  "instead means lifting it out of the potential, i.e. not computing at depth. Reduced escaping power = colder output, not less output "
                  "per unit of entropy; detectability shifts to the gravitational signature of the required mass.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E84_matched_throughput_audit.json"), "w"), indent=1, default=float)
for r_ in out["aperture_comparison"]["rows"]: print(r_)
print(out["material_limit"]); print("crossover area", out["crossover_area_m2"])
