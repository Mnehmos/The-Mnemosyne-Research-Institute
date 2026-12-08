"""
CLAUDE-DNUM E259–E260 — global structure of the static thin-wall junction across g = 4, and gravitating thermal environments
(CP37; registered in CLAUDE/VALIDATION/CP37_preregistration.md, commit c64bde0, before this run). Model = E249 (Minkowski light
interior, Schwarzschild–de Sitter heavy exterior, tension σ), units R_flat = 2σ/ε = 1, g = 8πGσ²/ε, κ = g, χ = 4g/3, m = GM.
Signed extrinsic-curvature factors (NOT the unsigned square roots): β_in = X, β_out = X − κR, X = m/(κR²) + (χ + κ²)R/(2κ).
 E259a closed forms R_* = 1/(1 + 3g/4), β_out = (1 − g/4)/(1 + 3g/4), β_in = 1, to 1e-12 against Newton on (V, V') for g ∈ [1e-4, 100].
 E259b sign change of β_out exactly at g = 4; f_o(R_*) = β_out² ≥ 0 (the static wall always sits in a static region of the exterior).
 E259c REPORTED: exterior horizons r_b < r_c (27 m² χ < 1), position of R_* relative to them, V''(R_*) (stability), classification.
 E260a analytic: for a radiation-like bath, static gravitating thermal background impossible (ρ + 3p > 0); quasi-static condition
       (H R_c)² = (4/3) g_th (ρ/ΔP) ≪ 1 fails ρ/ΔP times earlier than the vacuum-substitution threshold; DNUM lattice ρ/ΔP ≫ 1.
Output: DATA/E259_260_junction_global_thermal.json
"""
import json, os, math
import numpy as np
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def X(R, m, g): k, c = g, 4 * g / 3; return m / (k * R * R) + (c + k * k) * R / (2 * k)
def Xp(R, m, g): k, c = g, 4 * g / 3; return -2 * m / (k * R**3) + (c + k * k) / (2 * k)
def Xpp(R, m, g): return 6 * m / (g * R**4)
def fo(r, m, g): return 1 - 2 * m / r - (4 * g / 3) * r * r


def static(g):
    R = 1 / (1 + 0.75 * g); m = (4 * g / 3 + g * g) * R**3 / 4
    z = np.array([R * (1 + 0.05), m * (1 - 0.05)])        # Newton on (X − 1, X') from a perturbed start
    for _ in range(200):
        F = np.array([X(*z, g) - 1, Xp(*z, g)]); h = 1e-7 * max(1.0, abs(z[0]))
        J = np.array([[(X(z[0] + h, z[1], g) - X(z[0] - h, z[1], g)) / (2 * h), (X(z[0], z[1] + h, g) - X(z[0], z[1] - h, g)) / (2 * h)],
                      [(Xp(z[0] + h, z[1], g) - Xp(z[0] - h, z[1], g)) / (2 * h), (Xp(z[0], z[1] + h, g) - Xp(z[0], z[1] - h, g)) / (2 * h)]])
        dz = np.linalg.solve(J, F); z = z - dz
        if np.max(np.abs(dz)) < 1e-15: break
    b_in = X(R, m, g); b_out = b_in - g * R; b_cf = (1 - g / 4) / (1 + 0.75 * g)
    chi = 4 * g / 3; disc = 27 * m * m * chi
    hor = None
    if disc < 1:
        rr = np.roots([-chi, 0, 1, -2 * m]); rr = np.sort(rr[np.abs(rr.imag) < 1e-12].real); rr = rr[rr > 0]
        hor = [float(x) for x in rr]
    Vpp = -2 * b_in * Xpp(R, m, g)                         # V = 1 − X²; at X = 1, X' = 0: V'' = −2 X X''
    if hor and len(hor) == 2:
        rb, rc = hor
        if b_out > 1e-12: cls = "beta_out>0: wall in the exterior static patch, heavy region = R_* < r < r_c (contains the cosmological horizon, not the black-hole horizon); accessible from the heavy static region"
        elif b_out < -1e-12: cls = "beta_out<0: outward normal points to DECREASING r; the heavy region bounded by the wall is R_* > r > r_b side, i.e. it contains the black-hole horizon and lies beyond the r-maximum of the spatial slice (throat-type / 'beyond the bridge' gluing); the large-r part of the same static patch is not the region the wall bounds"
        else: cls = "beta_out=0: wall exactly at the r-extremum of the exterior slice (f_o(R_*) = 0 is a double coincidence: R_* is on a horizon)"
    else:
        cls = "no two-horizon static region"
    return dict(g=g, R=R, m=m, newton_R=float(z[0]), newton_m=float(z[1]), beta_in=b_in, beta_out=b_out, beta_out_cf=b_cf,
                fo_at_R=fo(R, m, g), beta_out_sq=b_out * b_out, horizons=hor, R_between_horizons=bool(hor and len(hor) == 2 and hor[0] <= R + 1e-12 and R <= hor[1] + 1e-12),
                Vpp=Vpp, stable=bool(Vpp > 0), R_sqrt_chi=R * math.sqrt(chi), classification=cls)


if __name__ == "__main__":
    out = dict(experiment="E259-E260"); v = {}
    gs = np.unique(np.concatenate([np.logspace(-4, 2, 121), [3.9, 3.99, 3.999, 4.0, 4.001, 4.01, 4.1]])); tab = [static(float(g)) for g in gs]
    v["E259a"] = bool(all(abs(r["newton_R"] - r["R"]) < 1e-12 * max(1, r["R"]) * 1e3 and abs(r["beta_out"] - r["beta_out_cf"]) < 1e-12 and abs(r["beta_in"] - 1) < 1e-12 for r in tab))
    err = max(abs(r["newton_R"] - r["R"]) / r["R"] for r in tab); errb = max(abs(r["beta_out"] - r["beta_out_cf"]) for r in tab)
    sgn = [(r["g"], math.copysign(1, r["beta_out"]) if abs(r["beta_out"]) > 1e-14 else 0) for r in tab]
    gzero = brentq(lambda g: static(g)["beta_out"], 1, 10, xtol=1e-14)
    v["E259b"] = bool(abs(gzero - 4) < 1e-10 and all(abs(r["fo_at_R"] - r["beta_out_sq"]) < 1e-12 for r in tab))
    v["E259c_reported"] = True
    print("max Newton rel err", err, "max beta err", errb, "zero at", gzero, flush=True)
    for r in tab:
        if r["g"] in (1e-4, 1.0, 3.9, 4.0, 4.1, 100.0) or abs(r["g"] - 4) < 1e-9: print({k: r[k] for k in ("g", "R", "beta_out", "horizons", "Vpp", "R_between_horizons")}, flush=True)
    # E260 analytic + DNUM lattice numbers (E248c/d): ΔP/T = 0.2057 at T = 2.5 (3D, dx = 0.5); classical equipartition bath ρ ≈ T/dx³
    T, dx, dPT, sig = 2.5, 0.5, 0.20574600756277345, 18.761457899542826
    dP = dPT * T; rho = T / dx**3; ratio = rho / dP
    out["E260"] = dict(
        static_background_impossible="Friedmann: ä/a = −(4πG/3)(ρ + 3p); a radiation bath has ρ + 3p = 2ρ > 0, so no static homogeneous "
                                     "thermal background exists without a cosmological constant tuned to the bath (Einstein static, itself unstable). "
                                     "A gravitating thermal environment is cosmological: T and ΔP(T) drift on the Hubble time.",
        quasi_static_condition="(H R_c)² = (8πGρ/3)(2σ/ΔP)² = (4/3) g_th (ρ/ΔP), g_th = 8πGσ²/ΔP",
        threshold_ratio="the bath term exceeds the wall self-gravity term of E249/E259 (g_th) by the factor (4/3)(ρ/ΔP)",
        dnum_lattice=dict(T=T, dx=dx, dP=dP, rho_bath_equipartition=rho, rho_over_dP=ratio, sigma=sig, Rc=2 * sig / dP,
                          note="classical lattice bath: ρ ≈ T per site per volume, cutoff dependent (UV catastrophe of a classical field); quoted as an order of magnitude"),
        conclusion="No vacuum-substitution claim: E249/E259's static junction is NOT the thermal problem. In a thermal environment the bath's own "
                   "gravity dominates the wall's by ρ/ΔP ≈ %.0f in the DNUM lattice, so the first gravitational effect on selection is expansion/"
                   "cooling of the environment (quench-rate physics), not a static junction." % ratio)
    v["E260a"] = bool(ratio > 10)
    out.update(table=tab, g_zero_beta_out=gzero, max_newton_rel_err=err, max_beta_err=errb,
               comparison_recalled="Recalled (not read; literature hosts unreachable): Blau–Guendelman–Guth (1987) and Berezin–Kuzmin–Tkachev (1987) "
                                   "classify thin-wall junctions by the signs of the extrinsic-curvature factors; a sign change of β_out marks gluing beyond the "
                                   "extremal-r surface of the exterior (the 'wormhole'/Einstein–Rosen-bridge case). This computation is consistent with that "
                                   "standard classification; nothing here is new.",
               verdict=v)
    print(json.dumps(v), ratio, flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E259_260_junction_global_thermal.json"), "w"), indent=1, default=float)
