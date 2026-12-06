"""
CLAUDE-DNUM E73 — Directive 19 item 9: which bounce mechanisms survive anisotropy (Bianchi-I shear ∝ a^-6)?

Effective Friedmann equation in the collapse phase, x = a/a0, matter with p = w rho (rho ∝ x^-3(1+w)), shear S x^-6:
  class Q  ('rho^2' corrections: LQC isotropic effective, negative-tension braneworld):  H^2 ∝ rho(1 - rho/rho_c) + S x^-6
  class EC (Einstein–Cartan spin fluid, torsion ∝ n^2 ∝ x^-6 for every w):              H^2 ∝ rho - B x^-6 + S x^-6
A bounce requires H^2 = 0 at some x < 1 with H^2 > 0 before. Analytic: EC bounces iff S < B (any w < 1); class Q bounces
for every S when w > 0 (rho^2 ∝ x^-6(1+w) dominates x^-6), and iff S < A/rho_c-type threshold when w = 0 (dust).
Checked numerically on a grid. The full LQC Bianchi-I effective dynamics (Ashtekar & Wilson-Ewing 2009, recalled) bounds
the shear itself and bounces generically; class Q is only the isotropic correction plus classical shear.
Output: DATA/E73_bounce_mechanisms.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E73", python=platform.python_version())
x = np.geomspace(1, 1e-12, 200001)
def bounce(H2):
    v = H2(x); neg = np.where(v <= 0)[0]
    return (True, float(x[neg[0]])) if neg.size and np.all(v[:neg[0]] > 0) else (False, None)
grid = {}
for w in [0.0, 1 / 3, 1.0]:
    for S in [0.0, 1e-13, 1e-7, 1e-3, 1.0, 1e3]:
        rc = 1e12                                   # rho_c / rho0 (bounce density ratio)
        Bec = 1e-6                                  # EC torsion coefficient (bounce at x^(3(1-w)) ~ B for S = 0)
        HQ = lambda xx: xx**(-3 * (1 + w)) * (1 - xx**(-3 * (1 + w)) / rc) + S * xx**-6
        HE = lambda xx: xx**(-3 * (1 + w)) - Bec * xx**-6 + S * xx**-6
        bq, xq = bounce(HQ); be, xe = bounce(HE)
        grid[f"w={w:.3f}|S={S:g}"] = dict(classQ_bounce=bq, classQ_x=xq, EC_bounce=be, EC_x=xe)
out["A_grid"] = grid
out["A_params"] = dict(rho_c_over_rho0=1e12, EC_B=1e-6, note="S in units of rho0 (shear energy fraction at x = 1)")
out["B_analytic"] = {
    "EC": "torsion ∝ n^2 ∝ x^-6 for any w: same scaling as shear => bounce iff S < B: fine-tuned for every equation of state",
    "class Q, w > 0": "rho^2 ∝ x^-6(1+w) beats shear x^-6 at small x => bounce for every finite S (generic)",
    "class Q, w = 0 (dust)": "rho^2 ∝ x^-6 = shear scaling => bounce iff S < rho0/rho_c: fine-tuned like EC",
    "LQC Bianchi I (recalled)": "full effective dynamics caps all directional Hubble rates: generic bounce",
    "stiff w = 1": "EC: matter, torsion and shear all ∝ x^-6 — bounce iff B > S + 1 (in rho0 units)"}
out["C_implication"] = ("If the collapsing interior is relativistically hot (w ≈ 1/3) near the bounce, a rho^2-type mechanism is "
                        "robust to anisotropy while EC torsion is not; DNUM's 'parent collapse -> child universe' hypothesis "
                        "is therefore not tied to EC's fine-tuning. Whether the interior is dust-like or radiation-like at "
                        "bounce density, and inner-horizon (mass-inflation) instability, remain open.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E73_bounce_mechanisms.json"), "w"), indent=1, default=float)
for k, v in grid.items(): print(k, v)
