"""
CLAUDE-DNUM E61 — Directive 18 item 5: energy-ledger reconciliation, the general heat-deposition penalty, and the
etendue cap on a hole as a heat sink.

A  Efficiencies (from E35, exact Kerr escape classification of a Novikov–Thorne disc): binding 1 − E_isco vs ESCAPING
   radiation; audit of which experiments used which; E53 fuel recomputed with the escaping value (CL-41 re-applied).
B  Ledger definitions per kg of delivered fuel: binding released, escaping (extracted), captured (returned to the hole),
   collected (f_cov × escaping), useful (η_c × collected), dissipated (= collected when work is consumed locally),
   uncollected (leaves as the disc's own radiation), hole mass growth.
C  Heat-deposition penalty for ANY deposited (dE, dJ = l dE): from the first law dM = (κ/8π)dA + Ω_H dJ and M_irr² = A/16π,
   d(M − M_irr)/dE = 1 − (1 − Ω_H l)/(4 κ M_irr). Physically accessible l: photons from a distant isotropic source
   (area-weighted over the capture cross-section, equatorial view: Bardeen shadow), polar view (l = 0), prograde-grazing
   photons (ξ at the prograde photon orbit), matter dropped from rest at infinity (marginally bound L±).
D  Etendue (radiance-conservation) cap: a hole cannot absorb more than σ T⁴ A_cap from radiation of temperature T at
   infinity, A_cap = capture cross-section (27π M² at a = 0). Heat at 300 K: capped at ~1e13 W (10 M⊙) to ~1e31 W (1e10 M⊙).
Output: DATA/E61_energy_ledger_reconciliation.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E61", python=platform.python_version())
G, c, Msun, sig, Me = 6.674e-11, 2.998e8, 1.989e30, 5.670374e-8, 5.972e24

e35 = json.load(open(os.path.join(ROOT, "DATA", "E35_neon_d14_checks.json")))["B_disk_capture"]
A = {k: dict(binding=v["eta_binding"], escaping=v["eta_escaping"], captured_share=v.get("captured_share")) for k, v in e35.items()}
e53 = json.load(open(os.path.join(ROOT, "DATA", "E53_integrated_infrastructure.json")))["matched_output"]
fuel_bind = e53["Pu=1e+26|accretion"]["fuel_Mearth"]
fuel_esc = fuel_bind * A["0.998"]["binding"] / A["0.998"]["escaping"]
fus = e53["Pu=1e+26|fusion"]["fuel_Mearth"]
out["A_efficiencies"] = A
out["A_E53_correction"] = dict(fuel_binding_Mearth=fuel_bind, fuel_escaping_Mearth=fuel_esc,
                               advantage_vs_fusion_binding=fus / fuel_bind, advantage_vs_fusion_escaping=fus / fuel_esc)
out["A_audit"] = {
    "E30": "binding (0.057–0.321) — erratum CL-41 already recorded in CP09",
    "E35": "computes both; source of the escaping values (correct)",
    "E39": "uses escaping (E35-B) × covering × conversion (correct)",
    "E49-B": "binding (0.057 / 0.155 / 0.32) — CL-41 error repeated; fuel 18–103 M⊕ becomes 19–103 M⊕ (a=0.998: 18 → 19)",
    "E53": "binding 0.321 — CL-41 error repeated; 38.2 → %.1f M⊕; advantage 45× → %.0f×" % (fuel_esc, fus / fuel_esc),
}
print(out["A_E53_correction"])

# B ledger per kg delivered (a = 0.998, f_cov = 1, eta_c = 0.48)
a = A["0.998"]; fcov, etac = 1.0, 0.48
B = dict(binding_released=a["binding"], escaping=a["escaping"], captured_by_hole=a["binding"] - a["escaping"],
         collected=fcov * a["escaping"], useful=etac * fcov * a["escaping"], dissipated_local=fcov * a["escaping"],
         hole_mass_growth=1 - a["escaping"], units="fractions of delivered rest-mass energy m c^2")
out["B_ledger_per_kg"] = B

# C penalty
def kerr(a):
    rp, rm = 1 + np.sqrt(1 - a * a), 1 - np.sqrt(1 - a * a)
    OmH = a / (2 * rp); kap = (rp - rm) / (2 * (rp * rp + a * a)); Mirr = np.sqrt(rp / 2)
    return rp, OmH, kap, Mirr
def penalty(a, l):
    rp, OmH, kap, Mirr = kerr(a); return 1 - (1 - OmH * l) / (4 * kap * Mirr)
def shadow(a, n=20001):
    rp1 = 2 * (1 + np.cos(2 / 3 * np.arccos(-a))); rm1 = 2 * (1 + np.cos(2 / 3 * np.arccos(a)))
    r = np.linspace(rp1, rm1, n)
    xi = (r * r * (3 - r) - a * a * (r + 1)) / (a * (r - 1))
    eta = r**3 * (4 * a * a - r * (r - 3)**2) / (a * a * (r - 1)**2)
    beta = np.sqrt(np.clip(eta, 0, None))
    # polygon in (xi, beta): upper branch then lower branch reversed
    X = np.concatenate([xi, xi[::-1]]); Y = np.concatenate([beta, -beta[::-1]])
    cross = X * np.roll(Y, -1) - np.roll(X, -1) * Y
    Area = 0.5 * np.sum(cross); Cx = np.sum((X + np.roll(X, -1)) * cross) / (6 * Area)
    return abs(Area), Cx, xi.min(), xi.max()
C = {}
for av in [0.5, 0.9, 0.998]:
    Area, xi_mean, xi_min, xi_max = shadow(av)
    rp, OmH, kap, Mirr = kerr(av)
    lmb_pro, lmb_ret = 2 * (1 + np.sqrt(1 - av)), -2 * (1 + np.sqrt(1 + av))
    C[f"a={av}"] = dict(Omega_H=OmH, factor_1_over_4kappaMirr=1 / (4 * kap * Mirr),
        l0_isotropic_or_polar=penalty(av, 0.0),
        photons_equatorial_beam_mean=penalty(av, xi_mean), mean_xi=xi_mean,
        photons_prograde_grazing=penalty(av, xi_max), xi_max=xi_max,
        photons_retrograde_grazing=penalty(av, xi_min), xi_min=xi_min,
        matter_from_rest_prograde_marginal=penalty(av, lmb_pro), matter_from_rest_retro_marginal=penalty(av, lmb_ret),
        reversible_threshold_l=1 / OmH, capture_area_equatorial=Area)
    print(av, {k: round(v, 3) for k, v in C[f"a={av}"].items()})
C["a=0_capture_area_check"] = dict(expected=27 * np.pi)
C["note"] = ("penalty > 0 means the extractable reservoir grows (deposit carries enough angular momentum); "
             "check vs E57: l = 0 at a = 0.998 gives -10.53")
out["C_penalty"] = C

# D etendue cap
D = {}
for name, M in [("10 Msun", 10), ("4e6 Msun", 4e6), ("1e10 Msun", 1e10)]:
    rg = G * M * Msun / c**2; Acap = 27 * np.pi * rg**2
    D[name] = dict(A_cap_m2=Acap, **{f"Pmax_W_at_{T}K": sig * T**4 * Acap for T in [3, 30, 300, 3000]},
                   **{f"Tmin_K_for_{P:g}W": (P / (sig * Acap))**0.25 for P in [1e20, 1e26, 1e30]})
    print(name, {k: f"{v:.3g}" for k, v in D[name].items()})
out["D_etendue_cap"] = D
out["D_note"] = ("Radiance (I_nu/nu^3) is invariant along rays, so a hole fed by radiation that is thermal at T as seen from far "
                 "away absorbs at most sigma T^4 A_cap. Waste heat at 300 K exceeding this must first be pumped to higher "
                 "temperature (work Q (T_min/T - 1)) — a hole is a large heat sink only for SMBH masses or for hot heat.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E61_energy_ledger_reconciliation.json"), "w"), indent=1, default=float)
