"""CP28 figures.
FIGURES/CLAUDE-DNUM-CP28_overview.png : (a) E153 endpoint: single branch diverges like c ln N, paired series converges;
 (b) E155 budget B_eff(V) for p = 1,3,5,7 and the realised max ln q (p = 3); (c) E156 max 2m/R vs M0/M_crit;
 (d) E157 CI18 boundary compactness C = (adot^2+1) sin^2 chi_b along the hero run.
FIGURES/CLAUDE-DNUM-CP28_causal.png : SCHEMATIC causal (Penrose-type) diagrams — drawn, not computed:
 (A) horizonless bounce (M < M_crit), (B) temporary trapped region with outer and inner apparent horizons (black-to-white),
 (C) eternal RN-type tower: Cauchy horizon (CP27 obstruction), (D) Farhi–Guth-type inflating bubble: wall beyond the bridge."""
import json, os, math, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")

e153, e155, e156 = D("E153_endpoint_correction.json"), D("E155_degenerate_focusing.json"), D("E156_horizon_avoiding.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))

a = ax[0, 0]
c1 = math.sqrt(6) / 8
N = np.array([x["N"] for x in e153["branch1_partial_sums"]]); S1 = np.array([float(x["partial_sum_branch1"]) for x in e153["branch1_partial_sums"]])
a.semilogx(N, S1, "o-", c="#d62728", label="branch 1 partial sum")
a.semilogx(N, S1 - c1 * np.log(N), "s--", c="#1f77b4", label="branch 1 − (√6/8) ln N  (converges)")
a.axhline(0, c="0.6", lw=0.5)
a.set_xlabel("N terms"); a.set_ylabel("partial sum"); a.legend(fontsize=7)
a.set_title("(a) E153: each ₃F₂ branch has excess 0 and diverges like ±(√6/8) ln N;\nonly the paired series converges (to 3√2π/4)", fontsize=8)

b = ax[0, 1]
V = e155["sine_budget"]["V"]
for p, col in (("1", "k"), ("3", "#d62728"), ("5", "#2ca02c"), ("7", "#1f77b4")):
    b.loglog(V, e155["sine_budget"]["B_eff"][p], "-", c=col, label=f"B_eff, p = {p}  (∝ V^(1/p))")
s3 = e155["sine_max_lnq_p3"]
b.loglog(s3["V"], s3["max_lnq"], "o", c="#d62728", label="realised max ln q, p = 3")
b.set_xlabel("trapped-region duration V (toy units)"); b.set_ylabel("ln q / budget"); b.legend(fontsize=7)
b.set_title("(b) E155: degenerate inner horizons slow the blueshift to V^(1/p);\nthey do not stop it (κ_eff corrected by 2^((p−1)/p))", fontsize=8)

c = ax[1, 0]
x = np.linspace(0.2, 3, 400)
c.plot(x, x**(2 / 3), "-", c="k", label="max 2m/R = (M₀/M_crit)^(2/3) (derived)")
c.plot([r["M0_over_Mcrit"] for r in e156["runs"]], [r["max_compactness"] for r in e156["runs"]], "o", c="#d62728", label="numerical collapse")
c.axhline(1, c="#1f77b4", ls="--", lw=0.8); c.axvline(1, c="#1f77b4", ls=":", lw=0.8)
c.text(1.05, 0.55, "M_crit = √(8/(9πρ_c))\n= exterior extremal mass\n≈ 0.83 m_P at Planck ρ_c", fontsize=7)
c.set_xlabel("M₀ / M_crit"); c.set_ylabel("max compactness 2m/R"); c.legend(fontsize=7, loc="upper left")
c.set_title("(c) E156: homogeneous effective collapse avoids trapping only for M₀ < M_crit", fontsize=8)

d = ax[1, 1]
from E157_ci18_junction import run
r = run("hero"); lna = np.log(r["a"] / r["a0"]); t = r["t"]
for chi, col in ((0.1, "#1f77b4"), (0.5, "#2ca02c"), (1.0, "#d62728")):
    C = (r["adot"]**2 + 1) * math.sin(chi)**2
    d.semilogy(t, C, c=col, label=f"χ_b = {chi}")
d.axhline(1, c="k", ls="--", lw=0.8)
kb = r["kb"]; d.axvline(t[kb], c="0.5", lw=0.6); d.text(t[kb] + 0.3, 1e-2, "torsion bounce", fontsize=7)
d.set_xlim(0, t[-1]); d.set_xlabel("cosmic time t (NEON units, 8πG = 1)"); d.set_ylabel("C = 2Gm/R of the boundary sphere")
d.legend(fontsize=7, loc="upper left")
d.set_title("(d) E157: every CI18 ball becomes anti-trapped (C > 1, Ṙ > 0) during ignition;\nballs with χ_b ≳ 0.81 are already trapped before the bounce", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP28_overview.png"), dpi=150)

# ---------------- schematic causal diagrams ----------------
fig, ax = plt.subplots(1, 4, figsize=(15, 5.2))
def frame(a, title):
    a.set_aspect("equal"); a.axis("off"); a.set_title(title, fontsize=8)

a = ax[0]; frame(a, "(A) horizonless bounce, M < M_crit\n(no trapped sphere; matter re-emerges)")
a.add_patch(Polygon([[0, -2], [1, -1], [0, 2] if False else [1, 1], [0, 2]], closed=True, fill=False))
a.plot([0, 0], [-2, 2], "k-", lw=1.2); a.text(-0.15, 0, "r = 0", rotation=90, fontsize=7, va="center")
yy = np.linspace(-1.6, 1.6, 50); a.fill_betweenx(yy, 0, 0.25 + 0.15 * yy**2 / 2.56, color="#f4a582", alpha=0.6)
a.text(0.35, 0, "matter: collapse → bounce\n→ re-expansion", fontsize=7)
a.text(0.6, -1.6, "ℐ⁻", fontsize=8); a.text(0.6, 1.55, "ℐ⁺", fontsize=8)

a = ax[1]; frame(a, "(B) temporary trapped region\n(outer + inner apparent horizon, black-to-white)")
a.add_patch(Polygon([[0, -2.5], [1.2, -1.3], [1.2, 1.3], [0, 2.5]], closed=True, fill=False)); a.plot([0, 0], [-2.5, 2.5], "k-")
th = np.linspace(0, math.pi, 100)
a.fill(0.7 * np.sin(th), -0.2 + 0.9 * np.cos(th) * 0.0 + np.linspace(-0.9, 0.9, 100)[::-1] * 0 + 0.9 * np.cos(th) - 0.4, color="#d6604d", alpha=0.35)
a.text(0.75, -0.6, "trapped\n(θ₊<0, θ₋<0)", fontsize=7)
a.fill(0.7 * np.sin(th), 0.9 * np.cos(th) + 1.0, color="#4393c3", alpha=0.35); a.text(0.75, 1.2, "anti-trapped", fontsize=7)
a.text(0.05, -0.15, "inner AH", fontsize=6, color="#b2182b"); a.text(0.55, -1.5, "outer AH", fontsize=6, color="#b2182b")
a.text(0.2, -2.35, "regular centre ⇒ inner AH (E156 lemma)", fontsize=6)

a = ax[2]; frame(a, "(C) eternal RN-type tower (CP27):\nCauchy horizon, mass inflation")
for k, col in ((0, "#d6604d"), (1, "#4393c3")):
    a.add_patch(Polygon([[0, k * 2], [1, k * 2 + 1], [0, k * 2 + 2], [-1, k * 2 + 1]], closed=True, fill=True, color=col, alpha=0.25 if k == 0 else 0.15))
a.add_patch(Polygon([[0, 0], [1, 1], [0, 2], [-1, 1]], closed=True, fill=False))
a.plot([1, 0], [1, 2], "r-", lw=2.2); a.text(0.55, 1.65, "CH (r₋)\nblueshift e^(κ₋v)", fontsize=7, color="r")
a.plot([0, 1], [0, 1], "k--", lw=0.8); a.text(0.55, 0.3, "event horizon", fontsize=7)
a.text(-0.95, 2.6, "'child' region\nbeyond r₋", fontsize=7)
a.set_ylim(-0.3, 4.2); a.set_xlim(-1.2, 1.4)

a = ax[3]; frame(a, "(D) inflating bubble with positive-tension wall:\nwall beyond the Einstein–Rosen bridge (β_out < 0)")
a.add_patch(Polygon([[-1, 0], [0, 1], [1, 0], [0, -1]], closed=True, fill=False)); a.add_patch(Polygon([[1, 0], [2, 1], [3, 0], [2, -1]], closed=True, fill=False))
a.plot([-1, 1, 3], [1, 1, 1], "k-", lw=1.8); a.plot([-1, 1, 3], [-1, -1, -1], "k-", lw=1.8)
a.text(1.6, 1.08, "r = 0 singularity", fontsize=6); a.text(-0.8, -1.25, "white-hole singularity", fontsize=6)
ww = np.linspace(-0.9, 0.9, 50); a.plot(-0.4 + 0.25 * ww**2, ww, "#2ca02c", lw=2)
a.text(-1.0, 0.1, "wall", fontsize=7, color="#2ca02c"); a.text(2.2, -0.05, "region I\n(our side)", fontsize=7)
a.text(-0.25, 1.35, "inflating dS interior attaches here →", fontsize=6)
a.text(-0.95, -1.7, "E158: σ > 0 and m_V = H²R³/2 > M ⇒ β_out < 0;\nsign change only at R ≤ 2M (trapped/anti-trapped)", fontsize=6)
a.set_xlim(-1.3, 3.2); a.set_ylim(-2.0, 1.8)
fig.suptitle("CP28 schematic causal structures (hand-drawn topology, NOT computed conformal compactifications)", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP28_causal.png"), dpi=150)
print("ok")
