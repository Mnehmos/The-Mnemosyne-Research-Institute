"""
CLAUDE-DNUM E106 — specialised gravitational industrial networks at matched useful output (Verification Order 06 item 4; PR06.3).
Useful output U = 1e26 W, split between computation (f_c) and manufacturing/habitation (1 - f_c). Ledgers kept separate:
acquired fuel, natural consumption, host resources (spin energy drawn), manufactured mass. Correlated technology draws
(Gaussian copula rho = 0.6, as E97). 1 Gyr.
  C1 centralised stellar hybrid-spin node: all functions co-located; all heat radiated to the sky (escapes).
  C2 centralised supermassive node (1e9 Msun): energy from the host by Blandford-Znajek, which needs magnetised inflow
     Mdot = P/(eta_BZ c^2); that inflow radiates L_acc = eps_rad Mdot c^2 (host load); computation and manufacturing at the
     host; all heat into a Class I swarm at x = 9 (outside the retrograde ISCO) with attainable fraction from E102.
  C3 distributed: energy at a stellar hybrid-spin node; computation's energy is beamed (laser) to a starved supermassive sink
     node at d = 8 kpc (diffraction-limited apertures D_t D_r = 2.44 lambda d), where its waste goes into the swarm;
     manufacturing and habitation stay at the energy node. Low-grade heat is never transported.
Observables: escaping thermal power, beam spill (narrowband), latency between nodes.
Output: DATA/E106_specialized_networks.json
"""
import json, os, platform
import numpy as np
from scipy.stats import norm
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.67430e-11; c = 2.99792458e8; SB = 5.670374419e-8; Msun = 1.98892e30; Mearth = 5.9722e24; yr = 3.15576e7; L = 1e9 * yr
pc = 3.0857e16
out = dict(experiment="E106", python=platform.python_version())
e102 = json.load(open(os.path.join(ROOT, "DATA", "E102_entropy_sink_reconciliation.json")))
rng = np.random.default_rng(106)
n = 20000
U = 1e26
# correlated technology block (higher z = better technology)
tech = ["rho_rad", "rho_ap", "tau", "eta_conv", "eta_beam", "recycle"]
C = np.full((6, 6), 0.6); np.fill_diagonal(C, 1.0)
Z = rng.multivariate_normal(np.zeros(6), C, n); Uq = norm.cdf(Z)
lu = lambda u, lo, hi: 10**(np.log10(lo) + u * (np.log10(hi) - np.log10(lo)))
rho_rad = lu(1 - Uq[:, 0], 0.01, 10.0); rho_ap = lu(1 - Uq[:, 1], 0.01, 10.0); tau = lu(Uq[:, 2], 1e3, 1e6) * yr
eta_conv = 0.3 + 0.6 * Uq[:, 3]; eta_beam = 0.3 + 0.5 * Uq[:, 4]; rec = 0.5 + 0.49 * Uq[:, 5]
f_c = rng.uniform(0.2, 0.8, n); T_r = rng.uniform(300, 600, n)
eta_BZ = rng.uniform(0.1, 1.4, n); eps_rad = 10**rng.uniform(-3, -1, n); lam = 10**rng.uniform(-7, -5, n)
spill = 10**rng.uniform(-6, -2, n)
f_att = rng.uniform(e102["F_attainable"]["p5"], e102["F_attainable"]["p95"], n)
Msmbh = 1e9; rg = G * Msmbh * Msun / c**2; d = 8e3 * pc
renew = lambda area, rho: area * rho * (1 + (L / tau) * (1 - rec))        # manufactured mass incl. replacements net of recycling
panel = lambda P, T: P / (2 * 0.9 * SB * T**4)
# ---------------- C1
heat1 = U / eta_conv
M1 = renew(panel(heat1, T_r), rho_rad)
host1 = heat1 * L
esc1 = heat1
# ---------------- C2
P2 = U / eta_conv
Mdot = P2 / (eta_BZ * c**2)
Lacc = eps_rad * Mdot * c**2
heat2 = P2 + Lacc
A_sw = 4 * np.pi * (9 * rg)**2
T2 = (heat2 / (f_att * 108 * np.pi * SB * rg**2))**0.25
cov2 = np.clip(heat2 / (f_att * 108 * np.pi * SB * 300.0**4 * rg**2), 0, None)   # swarm sized to the load at 300 K
T2 = np.full(n, 300.0)
M2 = renew(A_sw * np.minimum(cov2, 1.0), rho_rad)
esc2 = heat2 * (1 - f_att)
nat2 = Mdot * L                                    # inflow consumed (natural-consumption ledger)
host2 = P2 * L
# ---------------- C3
Uc = f_c * U; Um = (1 - f_c) * U
Pbeam_tx = Uc / eta_beam                           # electrical/optical power leaving the energy node
heat_energy_node = (Um + Pbeam_tx) / eta_conv - Pbeam_tx        # conversion losses
# (manufacturing/habitation end-use heat Um is already inside the generated power: not added again)
beam_loss = Pbeam_tx * (1 - eta_beam)                             # lost in transit (spill + aperture losses)
heat_sink = Uc
lam_opt = 10**rng.uniform(-7, -5, n)
D_ap = np.sqrt(2.44 * lam_opt * d)
M_ap = renew(2 * np.pi * (D_ap / 2)**2, rho_ap)
M3 = renew(panel(heat_energy_node, T_r), rho_rad) + M_ap
# swarm sized to the computation load only: coverage fraction needed at its capacity temperature 300 K
cov3 = np.clip(heat_sink / (f_att * 108 * np.pi * SB * 300.0**4 * rg**2), 0, None)
M3 = M3 + renew(A_sw * np.minimum(cov3, 1.0), rho_rad)
esc3 = heat_energy_node + heat_sink * (1 - f_att)   # beam_loss is spill/absorption, reported separately
spill3 = spill * Pbeam_tx
host3 = (Um + Pbeam_tx) / eta_conv * L
def q(x):
    return dict(p5=float(np.percentile(x, 5)), p50=float(np.median(x)), p95=float(np.percentile(x, 95)))
out["ledgers"] = {
    "C1_centralised_stellar": dict(acquired_fuel_kg=0.0, natural_consumption_kg=0.0, host_energy_J=q(host1), manufactured_Mearth=q(M1 / Mearth),
                                   escaping_W=q(esc1)),
    "C2_centralised_supermassive": dict(acquired_fuel_kg=0.0, natural_consumption_Mearth=q(nat2 / Mearth), host_energy_J=q(host2),
                                        manufactured_Mearth=q(M2 / Mearth), escaping_W=q(esc2), host_accretion_luminosity_W=q(Lacc),
                                        swarm_T_K=q(T2), sink_coverage_needed=q(cov2), eddington_ratio_of_inflow=q(Mdot * 0.1 * c**2 / (1.26e31 * Msmbh))),
    "C3_distributed": dict(acquired_fuel_kg=0.0, natural_consumption_kg=0.0, host_energy_J=q(host3), manufactured_Mearth=q(M3 / Mearth),
                           escaping_W=q(esc3), beam_spill_W=q(spill3), aperture_diameter_m=q(D_ap), aperture_mass_kg=q(M_ap),
                           sink_coverage_needed=q(cov3), latency_yr=d / c / yr)}
out["comparisons"] = dict(P_C3_escapes_less_than_C1=float(np.mean(esc3 < esc1)), median_esc_ratio_C3_C1=float(np.median(esc3 / esc1)),
                          P_C2_escapes_less_than_C3=float(np.mean(esc2 < esc3)), P_C3_manufactured_less_than_C1=float(np.mean(M3 < M1)),
                          P_C2_manufactured_less_than_C1=float(np.mean(M2 < M1)),
                          C2_host_luminosity_over_capacity=q(Lacc / (108 * np.pi * SB * 300.0**4 * rg**2)))
out["notes"] = ["Natural consumption in C2 is the magnetised inflow required by BZ: ~1.5e9 kg/s for 1e26 W, an Eddington ratio ~2e-15 (output), far below the "
                "starvation threshold of E98 (~3e-11): a supermassive host CAN be self-powered and starved, IF a magnetised (MAD-like) inflow "
                "can be sustained at so small a rate (not modelled; plasma physics unknown at this rate).",
                "C3's concealment gain is limited to the computation share f_c: manufacturing and conversion heat still escape at the energy node.",
                "Beam apertures are a negligible manufactured mass; the 26 kyr inter-node latency restricts C3 to latency-tolerant computation.",
                "Technology ranges are assumptions (copula rho = 0.6); not data."]
print(json.dumps(out["comparisons"], indent=1)); print({k: (v["manufactured_Mearth"]["p50"], v["escaping_W"]["p50"]) for k, v in out["ledgers"].items()})
json.dump(out, open(os.path.join(ROOT, "DATA", "E106_specialized_networks.json"), "w"), indent=1, default=float)
