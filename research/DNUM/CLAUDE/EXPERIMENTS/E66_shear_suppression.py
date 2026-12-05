"""
CLAUDE-DNUM E66 — Directive 18 item 9: can anything suppress shear enough for the Einstein–Cartan bounce (E58)?
and what anisotropy does parent spin actually produce (replacing the heuristic Σ ~ a*²)?

A  Spin -> shear, Newtonian homogeneous rotating dust spheroid (Lin–Mestel–Shu-type; Chandrasekhar index symbols A1, A3
   for an oblate spheroid), M = G = c = 1, conserved angular momentum J = (2/5) M a1² ω, a* = J/M². Start marginally bound
   at R0 = 1e3–1e4 M; integrate to mean radius 2M; Σ = σ²/(8πρ) (shear energy over Friedmann matter term, as in E58).
   Fit Σ ∝ a*^p. (Newtonian; relativistic rotating collapse not solved — flagged.)
B  Viscous damping: σ̇ = −3Hσ − Γσ, Γ = 16πG η_v/c²; kinetic η_v = ρ c ℓ/3 ⇒ Γ/H = 2 ℓ H/c (Knudsen number Kn = ℓH/c).
   Required mean Γ/H over the N = ⅓ ln(n_C/n0) collapse e-folds to bring Σ from Σ_A(a*) to the E58 threshold.
C  Particle production (Zel'dovich–Starobinsky order of magnitude, recalled): produced energy density ~ ħ H⁴/c³ at the
   bounce rate H_b = √(8πGρ_C/3), compared with ρ_C c² — upper bound on the shear energy it can absorb.
D  Comparison of bounce mechanisms (recalled, flagged): EC (torsion ∝ a⁻⁶, ties with shear), LQC effective Bianchi I
   (bounce generic, directional Hubble rates bounded), ΛCDM (no bounce needed), CNS (Smolin; no specific mechanism).
Output: DATA/E66_shear_suppression.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E66", python=platform.python_version())

def index_symbols(a1, a3):
    if abs(a1 - a3) / a1 < 1e-6: return 2 / 3, 2 / 3
    if a3 < a1:
        e = np.sqrt(1 - (a3 / a1)**2); s = np.arcsin(e)
        A1 = np.sqrt(1 - e * e) / e**3 * s - (1 - e * e) / e**2
        A3 = 2 / e**2 - 2 * np.sqrt(1 - e * e) / e**3 * s
    else:   # prolate (not expected)
        e = np.sqrt(1 - (a1 / a3)**2); L = np.log((1 + e) / (1 - e))
        A3 = (1 - e * e) / e**3 * (L - 2 * e); A1 = 1 - A3 / 2
    return A1, A3
def collapse(astar, R0):
    w0 = 2.5 * astar / R0**2; v0 = -np.sqrt(2 / R0); J0 = w0 * R0**2
    def rhs(t, y):
        a1, a3, v1, v3 = y; rho = 3 / (4 * np.pi * a1 * a1 * a3)
        A1, A3 = index_symbols(a1, a3); w = J0 / a1**2
        return [v1, v3, -2 * np.pi * rho * A1 * a1 + w * w * a1, -2 * np.pi * rho * A3 * a3]
    ev = lambda t, y: (y[0] * y[0] * y[1])**(1 / 3) - 2.0; ev.terminal = True
    ev2 = lambda t, y: y[2]; ev2.terminal = True; ev2.direction = 1        # equatorial bounce (centrifugal)
    sol = solve_ivp(rhs, [0, 1e9], [R0, R0, v0, v0], events=[ev, ev2], rtol=1e-11, atol=1e-13, max_step=R0**1.5 / 50)
    a1, a3, v1, v3 = sol.y[:, -1]; rho = 3 / (4 * np.pi * a1 * a1 * a3)
    th1, th3 = v1 / a1, v3 / a3; H = (2 * th1 + th3) / 3
    s2 = 0.5 * (2 * (th1 - H)**2 + (th3 - H)**2)
    w = J0 / a1**2
    return dict(reached_2M=bool(len(sol.t_events[0]) > 0), centrifugal_halt=bool(len(sol.t_events[1]) > 0),
                Sigma=s2 / (8 * np.pi * rho), vort_ratio=w * w / (8 * np.pi * rho), axis_ratio=a3 / a1)
A = {}
for R0 in [1e3, 1e4]:
    for ast in ([1e-6, 1e-5] if R0 == 1e4 else []) + [1e-4, 1e-3, 1e-2, 3e-2, 1e-1]:
        A[f"R0={R0:g}|a*={ast:g}"] = collapse(ast, R0)
        print(R0, ast, {k: (f"{v:.3e}" if isinstance(v, float) else v) for k, v in A[f"R0={R0:g}|a*={ast:g}"].items()})
xs = np.array([1e-6, 1e-5, 1e-4]); ys = np.array([A[f"R0=10000|a*={x:g}"]["Sigma"] for x in xs])
p, lnk = np.polyfit(np.log(xs), np.log(ys), 1)
out["A_spin_to_shear"] = A
out["A_fit"] = dict(exponent=p, coefficient=np.exp(lnk), note="small-spin asymptote Σ(2M) = k a*^p (p -> 4, k ≈ 1.03); steeper above a* ~ 1e-3; vorticity ratio ≈ 0.52 a*^2 — E58 heuristic Σ ~ a*^2 was the vorticity, not the shear")
print("fit Sigma = %.3g a*^%.3f" % (np.exp(lnk), p))

e58 = json.load(open(os.path.join(ROOT, "DATA", "E58_anisotropic_ec_collapse.json")))["B_physical_thresholds"]
nC = 2.32e85; B = {}
for name, v in e58.items():
    thr = v["Sigma0_threshold"]; N = np.log(nC / v["n0"]) / 3
    astar_new = (thr / np.exp(lnk))**(1 / p)
    for ast in [1e-3, 0.1, 0.9]:
        Si = np.exp(lnk) * ast**p
        need = max(np.log(Si / thr), 0) / (2 * N)
        B[f"{name}|a*={ast}"] = dict(Sigma_initial=Si, efolds_N=N, required_mean_Gamma_over_H=need, required_Knudsen=need / 2)
    B[f"{name}|a*_max_no_damping"] = astar_new
    print(name, "a*_max", f"{astar_new:.2e}", "N", round(N, 1), {k: round(B[f'{name}|a*={k}']['required_Knudsen'], 2) for k in [1e-3, 0.1, 0.9]})
out["B_viscous"] = B
out["B_note"] = ("Viscous (Navier–Stokes) damping needs Knudsen ≥ ~1 throughout the collapse, where hydrodynamics fails; "
                 "free-streaming matter does not isotropise exponentially. Not excluded, not available within its own validity.")

hbar, G, c = 1.054571817e-34, 6.674e-11, 2.998e8
rhoC = 3.89e58; Hb = np.sqrt(8 * np.pi * G * rhoC / 3)
out["C_particle_production"] = dict(H_bounce_s=Hb, produced_energy_density=hbar * Hb**4 / c**3, matter_energy_density=rhoC * c**2,
                                    ratio=hbar * Hb**4 / c**3 / (rhoC * c**2))
print(out["C_particle_production"])
out["D_mechanisms"] = {
    "Einstein–Cartan (Weyssenhoff)": "torsion ∝ a⁻⁶ = shear scaling: bounce requires Σ0 < n0/n_C (E58); fine-tuned",
    "LQC effective Bianchi I (recalled; Ashtekar & Wilson-Ewing 2009)": "bounce generic for all anisotropies — anisotropy is not an obstruction there",
    "Black-hole cosmology / CNS (Smolin)": "no specific bounce dynamics; inherits whatever mechanism is assumed",
    "ΛCDM": "no bounce; no anisotropy problem of this kind",
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E66_shear_suppression.json"), "w"), indent=1, default=float)
