"""
CLAUDE-DNUM E39 — Directive 15 item 6: gravitational energy ledger (binding / escaping / collected / useful), spin
evolution, delivery and the WORK H24 break-even applied to CLAUDE H34 (natural infrastructure substitution).
All energies per unit rest mass of fuel unless stated. Literature values are labelled (lit) and not recomputed.
A  Thin disk: binding 1 - E_isco; escaping (E35-B); collected = f_cov * escaping; useful = collected * eta_conv,
   eta_conv = 0.5 * Carnot(T_disk -> T_sink). Radiator area per useful watt at T_sink.
B  Spin evolution by thin-disk accretion from a = 0 (Bardeen 1970): integrate dM = E_isco dm0, dJ = L_isco dm0 to
   a = 0.998; check M/M0 = sqrt(6) at a = 1 (analytic).
C  Rotational energy reservoir 1 - M_irr/M; Penrose single decay (lit 0.207 extremal); superradiant peak amplification
   (lit Teukolsky & Press 1974: 0.003 scalar, 0.044 EM, 1.38 GW); MAD jet efficiency (lit TNM11: ~1.4 at a = 0.99);
   spin-down time of a MAD at Eddington ratio lambda.
D  Fusion (H -> He: 0.00712; stellar main-sequence burn fraction ~0.1, assumption) and fed micro-hole conversion (steady
   state converts 1.0 of fed rest mass to Hawking quanta; the escaping useful share depends on species, not computed).
E  Delivery: energy to bring 1 kg from rest at radius R (or at speed v) vs energy yield; H24 break-even mass flow
   mdot_min = O / (eta_ext * A_av * c^2) for overhead O; natural supply rates for environments (E34, assumptions).
Output: DATA/E39_energy_ledger.json
"""
import json, os, sys, platform
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun, sig, yr = 6.67430e-11, 2.99792458e8, 1.98892e30, 5.670374e-8, 3.15576e7
e35 = json.load(open(os.path.join(ROOT, "DATA", "E35_neon_d14_checks.json")))["B_disk_capture"]
out = dict(experiment="E39", python=platform.python_version())

# ---------------- A
A = {}
for a in ["0.0", "0.5", "0.9", "0.998"]:
    av = float(a); Eis = K.circular_E_L(K.r_isco(av), av)[0]
    for fcov in [0.1, 0.5, 0.9]:
        esc = e35[a]["eta_escaping"]; Tsink = 300.0; Tdisk = 1e5
        useful = fcov * esc * 0.5 * (1 - Tsink / Tdisk)
        A[f"a={a}|f_cov={fcov}"] = dict(binding=1 - Eis, escaping=esc, collected=fcov * esc, useful=useful,
                                       waste_heat=fcov * esc - useful,
                                       radiator_m2_per_useful_W=(fcov * esc - useful) / useful / (sig * Tsink**4))
out["A_thin_disk"] = A

# ---------------- B spin-up
def rhs(m0, y):
    M, J = y; a = min(J / M**2, 0.99999)
    r = K.r_isco(a); E, L = K.circular_E_L(r, a)
    return [E, L * M]                                # L per unit rest mass in units of M (G = c = 1)
def spin_at(target):
    ev = lambda m0, y: y[1] / y[0]**2 - target; ev.terminal = True
    s = solve_ivp(rhs, [0, 10], [1.0, 0.0], events=ev, rtol=1e-9, atol=1e-12, max_step=1e-3)
    return s.t_events[0][0], s.y_events[0][0]
B = {}
for tgt in [0.5, 0.9, 0.998]:
    m0, y = spin_at(tgt)
    B[f"a={tgt}"] = dict(rest_mass_accreted_over_M0=m0, M_over_M0=y[0])
B["analytic_M_over_M0_at_a1"] = np.sqrt(6.0)
# a = 0.9999 for the analytic comparison is reached near M/M0 -> sqrt(6)
m0, y = spin_at(0.9999); B["a=0.9999"] = dict(rest_mass_accreted_over_M0=m0, M_over_M0=y[0])
out["B_spin_up"] = B

# ---------------- C rotational reservoir and extraction channels
C = {}
for a in [0.5, 0.9, 0.99, 0.998, 1.0]:
    Mirr = K.irreducible_mass(a)
    C[f"a={a}"] = dict(rotational_fraction=1 - Mirr)
C["penrose_single_decay_max_lit"] = 0.207
C["superradiance_peak_amplification_lit"] = dict(scalar=0.003, EM=0.044, GW=1.38)
C["MAD_jet_efficiency_lit_a0.99"] = 1.4
# MAD spin-down time at Eddington ratio lam for M: t = E_rot / (eta * lam * L_Edd); L_Edd = 1.26e31 W per Msun
for M in [1e7, 1e9]:
    for lam in [1e-3, 1e-1]:
        Erot = C["a=0.99"]["rotational_fraction"] * M * Msun * c**2
        C[f"MAD_spin_down_yr|M={M:g}|lambda={lam:g}"] = Erot / (1.4 * lam * 1.26e31 * M) / yr
out["C_rotational"] = C

# ---------------- D fusion and micro holes
out["D_other"] = dict(fusion_H_to_He=0.00712, stellar_lifetime_yield_per_unit_stellar_mass=0.00712 * 0.1,
                      fed_micro_hole_conversion=1.0,
                      fed_micro_hole_note="steady state: every fed kilogram leaves as Hawking quanta; the escaping, collectable "
                                          "share depends on species fractions at T_H (neutrinos, gravitons) and is not computed here",
                      micro_hole_power_cap_W_per_kg_E32=6.32)

# ---------------- E delivery and H24 break-even
E = {}
for v in [1e5, 1e6, 3e7]:
    E[f"kinetic_delivery_J_per_kg|v={v:g}"] = 0.5 * v**2
    E[f"delivery_over_yield_eta0.057|v={v:g}"] = 0.5 * v**2 / (0.057 * c**2)
for O in [1e20, 1e26, 1e30, 1e35]:
    for eta in [0.057, 0.30]:
        for Av in [0.5, 0.9]:
            mdot = O / (eta * Av * c**2)
            E[f"H24_breakeven|O={O:g}W|eta={eta}|A={Av}"] = dict(mdot_kg_s=mdot, mdot_Msun_yr=mdot * yr / Msun)
nat = {"quiet hole, warm ISM Bondi (E34)": 1e24 / c**2 / 0.057,       # E34 quoted power at eta 0.057 -> mass flow
       "Sgr A* RIAF (lit ~1e-8 Msun/yr at the hole)": 1e-8 * Msun / yr,
       "TDE-averaged SMBH supply (E34, 1e-4/yr x 0.5 Msun)": 1e-4 * 0.5 * Msun / yr,
       "Seyfert 0.1 L_Edd, M = 1e7, eta 0.1": 0.1 * 1.26e31 * 1e7 / (0.1 * c**2)}
E["natural_supply_kg_s"] = nat
E["natural_supply_supports_overhead_W_eta0.3_A0.9"] = {k: v * 0.3 * 0.9 * c**2 for k, v in nat.items()}
out["E_delivery_H24"] = E

json.dump(out, open(os.path.join(ROOT, "DATA", "E39_energy_ledger.json"), "w"), indent=1, default=float)
print(json.dumps(B, indent=1, default=float))
print({k: v for k, v in C.items()})
print(A["a=0.998|f_cov=0.5"], A["a=0.0|f_cov=0.5"])
print(E["natural_supply_supports_overhead_W_eta0.3_A0.9"])
