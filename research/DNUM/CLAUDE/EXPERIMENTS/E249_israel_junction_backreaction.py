"""
CLAUDE-DNUM E249 — gravitational backreaction on the critical domain, constraint-preserving thin wall (CP36; registered in
CLAUDE/VALIDATION/CP36_preregistration.md, commit b753256). Spherical wall of tension σ; interior Minkowski (light/true, ρ_in = 0),
exterior Schwarzschild–de Sitter (heavy, ρ_out = ε, mass M). Israel junction (= Hamiltonian constraint across the shell), proper time τ:
   √(f_i + Ṙ²) − √(f_o + Ṙ²) = κR,  κ = 4πGσ,  f_i = 1,  f_o = 1 − 2GM/R − χR²,  χ = 8πGε/3
⇒ Ṙ² + V(R) = 0,  V = f_i − X²,  X = (f_i − f_o + κ²R²)/(2κR);  dynamics R̈ = −V'(R)/2.
Static critical bubble: V = 0 = V'. Flat limit: M = 4πσR² − (4π/3)εR³, R_* = 2σ/ε. Single dimensionless parameter
g = κ R_flat = 8πGσ²/ε (then χR_flat² = 4g/3). Limitation (stated in advance): DNUM's ΔP is thermal, not vacuum energy.
 E249a  g = 1e-4: |R_*/R_flat − 1| < 1e-3.
 E249b  integrating R̈ (from R_*(1+1e-3), Ṙ from the constraint), |Ṙ² + V| < 1e-8 over the run.
 E249c  REPORTED: R_*/R_flat and GM_*/R_* vs g; the g giving a 1 % shift; signs of both square roots (ε_i = ε_o = +1 check).
Output: DATA/E249_israel_junction_backreaction.json
"""
import json, os, math
import numpy as np
from scipy.optimize import fsolve, brentq
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def setup(g):
    # units: R_flat = 2σ/ε = 1; κ = 4πGσ = g; χ = 8πGε/3 = 4g/3; m = GM (length units)
    kap = g; chi = 4 * g / 3
    def X(R, m): return m / (kap * R * R) + (chi + kap * kap) * R / (2 * kap)
    def V(R, m): return 1 - X(R, m)**2
    def Vp(R, m): return -2 * X(R, m) * (-2 * m / (kap * R**3) + (chi + kap * kap) / (2 * kap))
    return V, Vp, kap, chi, X


def static(g):
    """closed form (derived in this script, checked numerically): V = 0 with Minkowski interior needs X = 1 (Ṙ = 0, √f_i = 1);
    V' = 0 ⇔ dX/dR = 0 ⇔ m = (χ + κ²)R³/4; then X = 1 ⇒ R_* = 4κ/(3(χ + κ²)), i.e. in physical units R_* = 2σ/(ε + 6πGσ²)."""
    V, Vp, kap, chi, X = setup(g)
    R = 4 * kap / (3 * (chi + kap * kap)); m = (chi + kap * kap) * R**3 / 4
    # independent numerical root polish (Newton on the 2x2 system) as a check of the closed form
    z = np.array([1.0, kap - chi / 2])
    for _ in range(100):
        F = np.array([V(z[0], z[1]), Vp(z[0], z[1])]); h = 1e-9
        J = np.array([[(V(z[0] + h, z[1]) - V(z[0] - h, z[1])) / (2 * h), (V(z[0], z[1] + h) - V(z[0], z[1] - h)) / (2 * h)],
                      [(Vp(z[0] + h, z[1]) - Vp(z[0] - h, z[1])) / (2 * h), (Vp(z[0], z[1] + h) - Vp(z[0], z[1] - h)) / (2 * h)]])
        try: z = z - np.linalg.solve(J, F)
        except np.linalg.LinAlgError: break
    Xs = X(R, m)
    return dict(g=g, R_over_Rflat=float(R), closed_form=float(1 / (1 + 0.75 * g)), newton_R=float(z[0]), GM=float(m),
                GM_over_R=float(m / R), residual_V=float(V(R, m)), residual_Vp=float(Vp(R, m)),
                sqrt_in=float(Xs), sqrt_out=float(Xs - kap * R), eps_out_positive=bool(Xs - kap * R > 0),
                converged=bool(abs(V(R, m)) < 1e-12 and abs(Vp(R, m)) < 1e-10))


if __name__ == "__main__":
    out = dict(experiment="E249"); v = {}
    gs = np.logspace(-4, 0, 41); tab = [static(g) for g in gs]
    for r in tab[::8]: print(r, flush=True)
    a = static(1e-4); v["E249a"] = bool(a["converged"] and abs(a["R_over_Rflat"] - 1) < 1e-3)
    # E249b constraint preservation
    g = 0.1; st = static(g); V, Vp, kap, chi, X = setup(g); m = st["GM"]; R0 = st["R_over_Rflat"] * (1 + 1e-3)
    Rd0 = math.sqrt(max(-V(R0, m), 0.0))
    sol = solve_ivp(lambda t, y: [y[1], -0.5 * Vp(y[0], m)], (0, 10), [R0, Rd0], rtol=1e-12, atol=1e-14, dense_output=True)
    cons = np.abs(sol.y[1]**2 + np.array([V(R, m) for R in sol.y[0]]))
    v["E249b"] = bool(cons.max() < 1e-8)
    # 1 % threshold
    shift = np.array([r["R_over_Rflat"] - 1 for r in tab])
    i = np.nonzero(np.abs(shift) > 0.01)[0]; g1 = float(gs[i[0]]) if i.size else None
    out.update(closed_form="R_* = 2σ/(ε + 6πGσ²); GM_* = (χ+κ²)R_*³/4 (Minkowski interior, SdS exterior)",
               newton_agrees=bool(all(abs(r["newton_R"] - r["R_over_Rflat"]) < 1e-8 for r in tab)), table=tab, E249a=a, E249b=dict(g=g, max_constraint_violation=float(cons.max()), R_end=float(sol.y[0, -1])),
               g_for_1pct=g1, sign_check_all=bool(all(r["eps_out_positive"] for r in tab if r["converged"])),
               dnum_note="g = 8πGσ²/ε. E188 field units carry no G; with σ = 18.85 and ε ≈ ΔP ~ 0.4 (E234), gravity is negligible iff "
                         "G ≪ 0.01 ε/(8πσ²) ≈ 4.5e-7 in field units. If the field units were Planckian (G = 1), g ≈ 2e4 ≫ 1.")
    out["verdict"] = v; print(json.dumps(v), g1, cons.max())
    json.dump(out, open(os.path.join(ROOT, "DATA", "E249_israel_junction_backreaction.json"), "w"), indent=1, default=float)
