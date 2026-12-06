"""
CLAUDE-DNUM E58 — Directive 17 item 8: does an Einstein–Cartan (EC) torsion bounce survive anisotropy and rotation?

Model (Bianchi I, dust with Weyssenhoff spin-fluid averaging; standard effective form): with n ∝ a^-3,
   H^2 = (8 pi G m/3) [ n (1 - n/n_C) + Sigma0 n^2 / n0 ],     n_C = 2.32e85 m^-3 (E51; rho_C = m n_C)
The torsion term (∝ -n^2 ∝ a^-6) and the Bianchi-I shear term (sigma^2 ∝ a^-6) scale IDENTICALLY, so their ratio is frozen
at its initial value: a bounce (H = 0 at finite n) exists iff Sigma0 < n0/n_C, where Sigma0 is the shear-to-matter energy
ratio at a reference density n0. Raychaudhuri check: dH/dt = -(3/2) n F'(n) integrated through the bounce (toy n_C).
Vorticity: Kelvin for dust gives omega ∝ a^-2, centrifugal term ∝ a^-4 — subdominant to a^-6 terms near the bounce, so it
cannot rescue a shear-dominated collapse; Ellis (1967, recalled, not re-derived): rotating, expanding/contracting dust with
geodesic flow cannot be shear-free — rotation implies shear.
Physical thresholds at horizon formation for M = 10, 4e6, 1e9 Msun (rho_hor = 3 c^6/(32 pi G^3 M^2), n0 = rho/m_n).
Heuristic: rotation with spin a* gives an anisotropy energy fraction ~a*^2 (order of magnitude, flagged heuristic).
Inner horizon / mass inflation: not modelled (Poisson–Israel; recalled) — recorded as an open obstruction.
Output: DATA/E58_anisotropic_ec_collapse.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E58", python=platform.python_version())
G, c, Msun, mn = 6.674e-11, 2.998e8, 1.989e30, 1.675e-27
nC = 2.32e85

# A toy dynamics in units 8 pi G m n0/3 = 1, n0 = 1
def run(nC_toy, Sig0, tmax=50.0):
    def F(n): return n * (1 - n / nC_toy) + Sig0 * n * n
    def Fp(n): return 1 - 2 * n / nC_toy + 2 * Sig0 * n
    def rhs(t, y):
        lna, H = y; n = np.exp(-3 * lna)
        return [H, -1.5 * n * Fp(n)]
    y0 = [0.0, -np.sqrt(F(1.0))]     # collapsing
    ev = lambda t, y: y[0] + 12.0; ev.terminal = True   # singular-ish: n > e^36
    sol = solve_ivp(rhs, [0, tmax], y0, rtol=1e-10, atol=1e-12, events=ev, max_step=0.01)
    lna = sol.y[0]; H = sol.y[1]
    bounced = bool(np.any(H > 0)); nmax = float(np.exp(-3 * lna.min()))
    # constraint drift H^2 - F
    drift = float(np.max(np.abs(H**2 - F(np.exp(-3 * lna))) / (1 + F(np.exp(-3 * lna)))))
    return dict(bounced=bounced, n_max=nmax, predicted_bounce=Sig0 < 1 / nC_toy,
                n_bounce_pred=(1 / (1 / nC_toy - Sig0)) if Sig0 < 1 / nC_toy else None, constraint_drift=drift)
A = {}
for Sig0 in [0, 1e-4, 5e-4, 9e-4, 1.1e-3, 1e-2]:
    A[f"nC=1e3|Sigma0={Sig0:g}"] = run(1e3, Sig0)
    print(Sig0, A[f"nC=1e3|Sigma0={Sig0:g}"])
out["A_toy_raychaudhuri"] = A

B = {}
for name, M in [("10 Msun", 10), ("4e6 Msun", 4e6), ("1e9 Msun", 1e9)]:
    rho = 3 * c**6 / (32 * np.pi * G**3 * (M * Msun)**2); n0 = rho / mn
    thr = n0 / nC
    B[name] = dict(rho_horizon=rho, n0=n0, Sigma0_threshold=thr,
                   spin_bound_heuristic_astar=np.sqrt(thr))
    print(name, B[name])
out["B_physical_thresholds"] = B
out["B_note"] = ("Bounce requires the shear-to-matter energy ratio at horizon formation below ~1e-42 (10 Msun) to ~1e-57 "
    "(1e9 Msun). Shear is not damped in Bianchi I (no viscosity), and rotation generates shear (Ellis). With the heuristic "
    "Sigma ~ a*^2 the collapsing body must have a* < 1e-21 to 1e-29 — no astrophysical collapse is that isotropic. "
    "Rescue routes not modelled: viscous/particle-production shear damping, quantum effects, non-Weyssenhoff spin averaging.")
out["C_status"] = {
    "EC bounce, isotropic": "conditional (E51)",
    "EC bounce with Bianchi-I shear": "fine-tuned: exact a^-6 degeneracy; threshold Sigma0 < n0/n_C (computed)",
    "rotation": "omega^2 ∝ a^-4 subdominant; implies shear (Ellis, recalled)",
    "inner horizon / mass inflation": "not modelled — open obstruction for rotating/charged collapse",
    "comparison": "Standard LCDM needs none of this; black-hole cosmology inherits E51 curvature identity + this fine-tuning",
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E58_anisotropic_ec_collapse.json"), "w"), indent=1, default=float)
