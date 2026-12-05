"""
CLAUDE-DNUM E69 — Directive 19 item 5: reconcile 27 pi, 108 pi and 112 pi (G = c = 1, r_g = M).

27 pi M^2   : projected absorption cross-section for a COLLIMATED beam from infinity (geometric optics, b_c = 3 sqrt3 M).
              P = F * 27 pi M^2 with F the beam's energy flux at infinity.
108 pi M^2  : isotropic radiation, thermal at T as measured at infinity (Class I rays, connected to past null infinity).
              Etendue of captured rays G = 4 pi^2 b_c^2 = 108 pi^2 M^2; radiance sigma T^4 / pi  =>  P = 108 pi sigma T^4 M^2
              = 4 x 27 pi (a sphere of cross-section A in an isotropic field absorbs 4 A x flux of one hemisphere... i.e. sigma T^4 * 4A).
112 pi M^2  : static emitters at LOCAL temperature <= T everywhere outside the horizon (P01/E12): Class I (108 pi) plus
              Class II (4 pi), rays that never reach infinity (emitters inside the photon sphere). Supremum, not engineering value.
Kerr        : Class I with isotropic illumination 4 sigma T^4 <A_shadow>: 108 pi (a=0) -> 95.83 pi (a = 0.998) (P01, E02).
E61 used sigma T^4 * 27 pi M^2 for 'radiation thermal at T as seen from far away' — a factor 4 too small. Recomputed here.
Also: local vs redshifted temperature, distant-time vs proper-time rates, geometric- vs wave-optics validity.
Output: DATA/E69_capture_normalisation.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, sig, hbar, kB = 6.67430e-11, 2.99792458e8, 1.98892e30, 5.670374419e-8, 1.054571817e-34, 1.380649e-23
out = dict(experiment="E69", python=platform.python_version())
rng = np.random.default_rng(69)

# A: critical impact parameter by orbit integration (u'' = -u + 3 u^2, M = 1)
def captured(b):
    ev = lambda phi, y: y[0] - 0.5; ev.terminal = True                    # reached r = 2
    turn = lambda phi, y: y[1]; turn.terminal = True; turn.direction = -1  # turning point (escape)
    sol = solve_ivp(lambda phi, y: [y[1], -y[0] + 3 * y[0]**2], [0, 50], [1e-6, 1 / b], events=[ev, turn], rtol=1e-11, atol=1e-13)
    return len(sol.t_events[0]) > 0
lo, hi = 5.0, 5.4
for _ in range(45):
    mid = 0.5 * (lo + hi); (lo, hi) = (mid, hi) if captured(mid) else (lo, mid)
out["A_b_crit"] = dict(numerical=lo, exact=np.sqrt(27), cross_section_over_pi=lo**2)
# B: etendue of captured rays from a large sphere (Monte Carlo, cos-weighted inward directions)
Rb = 1e3; n = 4_000_000; fmax = 1e-4                         # importance sampling: sin^2(theta) in [0, fmax] (b <= 10 M)
s2 = rng.uniform(0, fmax, n)                                  # sin^2(theta) uniform <=> cos-weighted hemisphere
bimp = Rb * np.sqrt(s2)
G_mc = 4 * np.pi * Rb**2 * np.pi * fmax * np.mean(bimp < np.sqrt(27))
out["B_etendue"] = dict(G_mc_over_pi2=G_mc / np.pi**2, G_exact_over_pi2=108.0, P_coeff_over_pi=G_mc / np.pi**2,
                        note="P = (sigma T^4/pi) G  =>  P/(sigma T^4 M^2) = G/pi = 108 pi")
out["C_coefficients"] = {
    "27pi": "collimated beam: P = F * 27 pi M^2 (projected cross-section)",
    "108pi": "isotropic, thermal at T_inf (Class I): P_inf = 108 pi sigma T_inf^4 M^2 (= 4 x 27 pi); Kerr 4<A_shadow>: 95.83 pi at a = 0.998",
    "112pi": "static emitters with local temperature <= T: supremum 108 pi + 4 pi (Class II from inside the photon sphere); "
             "opaque finite stacks reach <= 0.925 pi of the 4 pi part (CP03)",
    "temperatures": "Class I bound uses the temperature seen at infinity; a static emitter at r with local T_loc has "
                    "T_inf = T_loc sqrt(1 - 2M/r) on Class I rays",
    "rates": "All coefficients give power in distant (Killing) energy per distant time; a local observer at r sees rates "
             "and energies blueshifted by 1/sqrt(1-2M/r) each.",
    "killing_energy": "Captured photons have E_inf > 0 (Class I); negative-Killing-energy deposits exist only inside the "
                      "ergoregion (Kerr) and are the superradiant/Penrose channel of E57/E61, not a waste-heat channel."}
kerr = {"0.0": 108.0, "0.5": 105.9, "0.9": 99.7, "0.99": 96.4, "0.998": 95.83}   # P01/CP05 table (pi units)
out["C_kerr_classI_pi"] = kerr
# D: geometric-optics validity: M * omega_peak
D = {}
for Mname, M in [("10 Msun", 10.0), ("4e6 Msun", 4e6), ("1e10 Msun", 1e10)]:
    tg = G * M * Msun / c**3
    D[Mname] = {f"T={T}K": 2.821 * kB * T / hbar * tg for T in [3, 30, 300]}
out["D_M_omega_peak"] = D
out["D_note"] = ("M omega >> 1 in every case (>= 1e4): geometric optics holds; the low-frequency limit (absorption -> horizon area "
                 "16 pi M^2 for massless scalars, -> 0 for photons; recalled) is irrelevant for thermal heat at these masses.")
# E: recompute E61-D / E62-Q2
E = {}
for Mname, M in [("10 Msun", 10.0), ("4e6 Msun", 4e6), ("1e10 Msun", 1e10)]:
    rg = G * M * Msun / c**2
    for label, coeff in [("E61_27pi", 27 * np.pi), ("schw_108pi", 108 * np.pi), ("kerr_a0.998_95.83pi", 95.83 * np.pi),
                         ("static_sup_112pi", 112 * np.pi)]:
        A = coeff * rg**2
        E[f"{Mname}|{label}"] = dict(Pmax_W_at_300K=sig * 300**4 * A, Tmin_K_for_1e26W=(1e26 / (sig * A))**0.25,
                                     Tmin_K_for_1e30W=(1e30 / (sig * A))**0.25)
out["E_recomputed_caps"] = E
out["E_note"] = "Correct Class I cap is 4x E61's; T_min falls by 4^(1/4) = 1.414. E62's conclusions (cold sky equivalence) are unchanged."
json.dump(out, open(os.path.join(ROOT, "DATA", "E69_capture_normalisation.json"), "w"), indent=1, default=float)
print(out["A_b_crit"], out["B_etendue"]); print(D)
for k, v in E.items(): print(k, {a: f"{b:.3g}" for a, b in v.items()})
