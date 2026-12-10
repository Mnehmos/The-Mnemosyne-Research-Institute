"""
CLAUDE-DNUM E21 — DNUM-H12 / H13 break-even analysis with explicit, parametric costs (Directive 06 items 8-9).

No economic data are invented: every result is a closed-form condition in stated parameters, evaluated on
illustrative grids that are labelled as such.

  E21-A  Compute temperature under a mass budget.  Irreversible ops ~ P/(k T ln2 * x_overhead); infrastructure
         mass M = m_g P + Sigma_r A, A = P/(eps sigma T^4).  Ops per kg is maximised at
         T* = (3 Sigma_r / (eps m_g sigma))^(1/4).  Cold (N3) compute wins only if power is expensive in mass.
  E21-B  Archival: time dilation (factor 1/Gamma = 10.8 at the a=0.998 ISCO) vs cryogenic storage
         (Arrhenius slow-down exp[(E_a/k)(1/T_cold - 1/T_warm)]); retrieval energy from the ISCO (1 - e) c^2 per kg.
  E21-C  Beamed power between nodes: cold compute beats local compute iff eta_link * T_h / T_c > 1.
  E21-D  Communication latency between node classes (light time).
  E21-E  H13: flux-limited detectability of N equal nodes with fixed total luminosity, Euclidean regime:
         N_det ~ N (L_tot/N)^(3/2) = L_tot^(3/2) N^(-1/2)  -> concentration INCREASES detectable counts
         unless the emission is suppressed (e.g. captured by the horizon).
Output: DATA/E21_comparative_advantage.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sig, kB, c, pc, yr = 5.670374419e-8, 1.380649e-23, 299792458.0, 3.0856775814913673e16, 3.15576e7
out = dict(experiment="E21", python=platform.python_version())

A = {}
for Sr in [0.1, 1.0, 10.0]:                       # radiator areal mass, kg/m^2 (illustrative)
    for mg in [1e-5, 1e-4, 1e-3, 1e-2, 1.0, 65.0]:  # power-system specific mass, kg/W (illustrative)
        Ts = (3 * Sr / (0.9 * mg * sig)) ** 0.25
        A[f"Sigma_r={Sr}|m_g={mg:g}"] = dict(T_opt_K=Ts)
A["m_g_needed_for_T_opt_30K|Sigma_r=1"] = 3 * 1.0 / (0.9 * sig * 30 ** 4)
A["radiator_area_per_op_ratio_30K_vs_300K"] = (300 / 30) ** 3
out["E21-A"] = A

Gam = 0.09267030836536898; e_isco = 0.6790058343838
B = dict(time_dilation_gain=1 / Gam, retrieval_energy_J_per_kg=(1 - e_isco) * c ** 2)
for Ea in [0.5, 1.0, 1.5]:
    for Tc in [30.0, 77.0, 150.0]:
        B[f"arrhenius_gain|Ea={Ea}eV|T={Tc}K"] = float(np.exp(Ea * 1.602176634e-19 / kB * (1 / Tc - 1 / 300.0)))
out["E21-B"] = B

C = {}
for eta in [0.1, 0.3, 0.5, 0.9]:
    C[f"eta={eta}"] = dict(Tc_max_for_advantage_K=eta * 300.0)
out["E21-C"] = dict(rows=C, note="beamed-power compute at T_c beats local compute at 300 K iff T_c < eta * 300 K")

rg_sgr = 6.674e-11 * 4e6 * 1.98847e30 / c ** 2
D = {"ISCO_to_10rg_SgrA_s": 9 * rg_sgr / c, "SgrA_to_1pc_yr": pc / c / yr, "SgrA_to_Sun_yr": 8.2e3 * pc / c / yr}
out["E21-D"] = D

E = {}
for N in [1, 10, 100, 1e4, 1e6]:
    E[f"N={N:g}"] = dict(N_det_rel=N ** -0.5)
out["E21-E"] = dict(rows=E, note=("Euclidean flux-limited counts at fixed total luminosity, normalised to N = 1. "
                                  "Holds while sources are within a homogeneous volume and unresolved; inside a "
                                  "galaxy-limited volume where all nodes are above threshold, N_det = N."))
json.dump(out, open(os.path.join(ROOT, "DATA", "E21_comparative_advantage.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
