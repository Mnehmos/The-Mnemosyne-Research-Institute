"""CP24 overview: (a) E119 produced-radiation / background ratio vs time, (b) amplification vs isotropy for power-law
contraction, (c) E120 effective bounce: a(t) over one cycle, (d) three-limit status of kappa."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e119 = D("E119_bounce_backreaction.json"); e120 = D("E120_effective_bounce_collapse.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
a = ax[0, 0]; A = e119["A_energy_backreaction"]
for n, c in zip("SWRMX", ("#1f77b4", "#9467bd", "#2ca02c", "#d62728", "#ff7f0e")):
    a.loglog(A[n]["t_over_w"], np.array(A[n]["R_times_W2"]) / 100, c=c, lw=2, label=f"{n}: slope k^{A[n]['low_k_slope']:.1f}")
a.axhline(0.01, c="k", ls=":", label="1 % (R1)"); a.set_xlabel("t / w after the bounce"); a.set_ylabel("ρ_pert/ρ_bg for w = 10 t_P")
a.legend(fontsize=7); a.set_title("(a) E119: produced radiation vs background (sub-Hubble modes)", fontsize=9)
b = ax[0, 1]; Dd = e119["D_amplification_vs_isotropy"]; p = np.array(Dd["p"])
b.plot(p, Dd["two_nu_in"], c="#d62728", lw=2, label="IR amplification exponent 2ν_in (contracting phase)")
b.plot(p, Dd["shear_exponent"], c="#1f77b4", lw=2, label="shear growth exponent: Ω_σ ∝ a^-(6-2/p)")
b.axvspan(0, 1 / 3, color="#2ca02c", alpha=0.15, label="isotropy-stable (w ≥ 1)"); b.axhline(0, c="k", lw=0.8)
b.axvline(2 / 3, c="gray", ls="--"); b.text(0.67, 3.3, "matter\n(model M)", fontsize=7)
b.set_ylim(-4, 5); b.set_xlabel("contraction power p  (a ∝ |t|^p)"); b.legend(fontsize=7, loc="lower right")
b.set_title("(b) E119: strong amplification ⇒ anisotropy grows", fontsize=9)
c = ax[1, 0]
sys.path.insert(0, os.path.dirname(__file__))
from scipy.integrate import solve_ivp
# mild-rho_c illustration (rho_c = 1e3 rho0) so the bounce is visible on a linear axis
A_, B_ = 1.0, 1.0 / 1e3                                    # units a0 = 1: F = A/a - B/a^4 - 1 with A ~ 1, B = A^4/1e3 approx
F = lambda a: A_ / a - B_ / a**4 - 1
rhs = lambda t, y: [y[1], 0.5 * (-A_ / y[0]**2 + 4 * B_ / y[0]**5)]
a0 = 1.0
from scipy.optimize import brentq
a0 = brentq(lambda a: A_ * a**3 - B_ - a**4, 0.5, 1.5)
sol = solve_ivp(rhs, (0, 9), [a0, 0.0], max_step=1e-3, rtol=1e-10)
c.plot(sol.t, sol.y[0], c="#1f77b4", lw=2); c.axhline(a0, c="gray", ls=":", label="start radius a₀ (never exceeded)")
c.set_xlabel("proper time (arbitrary units; illustrative ρ_c ≈ 10³ ρ₀, physical cases in text)"); c.set_ylabel("a / a₀"); c.legend(fontsize=7)
c.set_title("(c) E120: effective bounce recollapses — no growth (C2), white hole (C3)", fontsize=8.6)
d = ax[1, 1]; d.axis("off")
rows = [["Limit", "Constraint", "κ status"], ["Mathematical", "Einstein + DEC", "≤ 0.4941679 (sat.)\n≤ 0.4943742 (strict)"],
        ["Physical", "+ causal material", "open (OQ-102; E123, E126)"], ["Engineering", "+ dynamically stable", "open (E124)"],
        ["Cosmogenesis", "E119 / E120", "M: tuned isotropy\neffective bounce: rejected"]]
tb = d.table(cellText=rows, loc="center", cellLoc="left", colWidths=[0.25, 0.3, 0.45]); tb.auto_set_font_size(False); tb.set_fontsize(8); tb.scale(1, 2.3)
d.set_title("(d) Three limits (PRS09 §4) and cosmogenesis status", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP24_overview.png"), dpi=150); print("ok")
