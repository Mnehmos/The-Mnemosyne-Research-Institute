"""
CLAUDE-DNUM E80 — Directive 20 item 10: can a parent's anisotropy survive into measurable child-universe observables?

Homogeneous channel only (perturbation-level inheritance, Agullo et al. 2020 arXiv:2006.01883, is unread).
Bianchi-I shear sigma^2 ∝ a^-6 (exact in GR for any perfect fluid); shear parameter Omega_s = sigma^2/(3H^2).
Post-bounce with no inflation: radiation era H^2 ∝ a^-4 -> Omega_s ∝ a^-2; matter era H^2 ∝ a^-3 -> Omega_s ∝ a^-3.
Inflation with N e-folds: Omega_s ∝ a^-6 (H const).
Assume the child universe emerges with Omega_s = 1 at a bounce temperature T_b (inheritance of an O(1) Kasner anisotropy),
then compute Omega_s today and compare with a CMB shear limit (sigma/H)_0 ~ 5e-11 (RECALLED, Saadeh et al. 2016;
not verified this checkpoint). Entropy-conserving scaling a ∝ 1/T (g_* changes ignored: factor-of-few accuracy).
Output: DATA/E80_shear_inheritance.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E80", python=platform.python_version())
T0 = 2.348e-13            # GeV, today
Teq = 0.8e-9              # GeV, matter-radiation equality (~ 0.8 eV)
lim_sigma_over_H = 5e-11
def omega_today(Tb, N=0.0):
    rad = (Teq / Tb)**2                    # Omega_s ∝ a^-2 from bounce to equality
    mat = (T0 / Teq)**3                    # ∝ a^-3 from equality to today (Lambda era ignored)
    return np.exp(-6 * N) * rad * mat
A = {}
for Tb in [1.2e19, 1e16, 1e10, 1e3, 1.0, 1e-3]:
    Om = omega_today(Tb); sH = np.sqrt(3 * Om)
    A[f"Tb={Tb:g} GeV"] = dict(Omega_s_today=Om, sigma_over_H_today=sH, detectable=bool(sH > lim_sigma_over_H))
out["A_no_inflation"] = A
# bounce temperature above which an O(1) inherited shear is invisible
Tcrit = Teq * np.sqrt((T0 / Teq)**3 * 3 / lim_sigma_over_H**2)
out["A_T_bounce_detectable_below_GeV"] = Tcrit
out["B_inflation"] = {f"N={N}": dict(sigma_over_H_today_Tb_planck=np.sqrt(3 * omega_today(1.2e19, N))) for N in [0, 5, 60]}
out["verdict"] = ("Homogeneous shear inherited at O(1) is erased far below CMB limits unless the bounce occurs below ~"
                  f"{Tcrit:.2g} GeV (i.e. a very low-energy bounce) — even without inflation. Geometric inheritance, if "
                  "observable at all, must ride on perturbation-level imprints (quadrupolar power, non-Gaussianity), which "
                  "requires the unread anisotropic-LQC perturbation literature.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E80_shear_inheritance.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
