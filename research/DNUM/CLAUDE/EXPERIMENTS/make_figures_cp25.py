"""CP25 overview: (a) E127 bounce correction to the period, (b) E128 causal diagram (RN-type tower, schematic),
(c) E129/E134a cycle map, (d) E133 shear and test-field spectrum."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e127, e129, e133 = D("E127_analytic_periodicity.json"), D("E129_cycle_map.json"), D("E133_multistage_contraction.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.6))

a = ax[0, 0]; bc = e127["bounce_correction"]
E = np.array([s["eps"] for s in bc["scan"]]); Y = np.array([s["dT_over_T"] for s in bc["scan"]])
a.loglog(E, Y, "o", c="#d62728", label="E120 quadrature (computed)")
ee = np.logspace(-8.5, -1.5, 100); f = bc["fit_eps56_eps1"]
a.loglog(ee, f["c56"] * ee**(5 / 6) + f["c1"] * ee, c="#1f77b4", lw=2, label=f"fit {f['c56']:.3f} ε^5/6 + {f['c1']:.3f} ε")
h = bc["fit_eps12_eps1_preregistered"]
a.loglog(ee, np.abs(h["c12"] * ee**0.5 + h["c1"] * ee), c="gray", ls="--", label="pre-registered ε^1/2 fit (REJECTED)")
a.set_xlabel("ε = ρ0/ρc"); a.set_ylabel("δT/T (bounce lengthens the period)"); a.legend(fontsize=7)
a.set_title("(a) E127: T = π√(R0³/2M)·(1 + c ε^5/6 + …), exactly ∝ M", fontsize=9)

b = ax[0, 1]; b.set_xlim(-1.9, 1.9); b.set_ylim(-0.45, 4.7); b.set_aspect("equal"); b.axis("off")
for n in range(2):                     # two blocks of the tower (schematic, not to scale)
    y0 = 2 * n
    # outer region (BH interior between r+ and r-) diamond and inner static core
    b.plot([0, 1, 0, -1, 0], [y0, y0 + 1, y0 + 2, y0 + 1, y0], c="k", lw=1)
    b.plot([1, 1.5, 1], [y0 + 1 - 1, y0 + 0.5 + 0.5, y0 + 2 - 0], c="#1f77b4", lw=1)
    b.text(1.12, y0 + 1, "AF\n#%d" % (n + 1), fontsize=7, va="center")
    b.text(0.35, y0 + 0.55, "BH", fontsize=7, ha="center")
    b.text(0.35, y0 + 1.45, "WH", fontsize=7, ha="center")
    b.plot([-1, -0.6, -1], [y0 + 1 - 0.4, y0 + 1, y0 + 1 + 0.4], c="#d62728", lw=1)
# matter boundary worldline: falls in from AF#1, bounces in the static core (left), emerges into AF#2
t = np.linspace(0, 1, 50)
b.plot(0.95 - 1.75 * t, 0.15 + 0.85 * t, c="#2ca02c", lw=2.5)
b.plot(-0.8 + 1.75 * t, 1.0 + 1.85 * t, c="#2ca02c", lw=2.5)
b.text(-0.95, 1.0, "bounce\n(R_min ≲ r₋,\nf = E² > 0)", fontsize=6, ha="right", color="#2ca02c")
b.text(0, 4.35, "next cycle → AF #3, … ; never back to AF #1", fontsize=7, ha="center")
b.text(0, -0.35, "AF #1 = parent: sees a permanent BH of mass M", fontsize=7, ha="center")
b.set_title("(b) E128: shell-free effective exterior ⇒ RN-type tower (schematic)\n"
            "every cycle crosses an inner horizon, κ₋/κ₊ = 4e35…7e63 (mass-inflation caveat)", fontsize=8)

c = ax[1, 0]
sys.path.insert(0, os.path.dirname(__file__))
from E129_cycle_map import turnaround, convert, K8
eps = np.linspace(0.0, 0.95, 40)
for ac, col in ((1e-6, "#d62728"), (0.3, "#ff7f0e")):
    comps = [(0.0, 1 / K8), (1 / 3, 0.0)]
    c.plot(eps, [turnaround(convert(comps, 0, 1, e, ac), ac) for e in eps], c=col, lw=2, label=f"dust→radiation at a_c = {ac:g}")
    comps = [(0.0, 1 / K8), (-1.0, 0.0)]
    c.plot(eps, [min(turnaround(convert(comps, 0, 1, e, ac), ac), 5) for e in eps], c=col, ls="--", lw=2,
           label=f"dust→vacuum (w = −1) at a_c = {ac:g}")
c.axhline(1, c="k", lw=0.8); c.set_ylim(0, 5.1); c.set_xlabel("fraction converted (energy conserved locally)")
c.set_ylabel("next turnaround a_max / a_max,0 (5 = no recollapse)"); c.legend(fontsize=7)
c.set_title("(c) E129: map = identity unless w changes; Δa_max ∝ sign(w_j − w_i)", fontsize=9)

d = ax[1, 1]
from E133_multistage_contraction import shear_two_fluid
N, Om, fe = shear_two_fluid()
d.semilogy(N, Om, c="#1f77b4", lw=2, label="Ω_σ (dust → w = 3, computed)")
d.semilogy(N, fe, c="gray", ls=":", label="ekpyrotic fraction")
A = e133["A_shear"]; d.axvline(A["N_at_half_dominance"], c="k", lw=0.8)
d.set_xlabel("contraction e-folds N (a = e^-N)"); d.set_ylim(1e-10, 2)
B = e133["B_spectrum"]; ks = [r["k"] for r in B["rows"]]; rat = [r["ratio"] for r in B["rows"]]
d.legend(fontsize=7, loc="lower right")
ins = d.inset_axes([0.58, 0.5, 0.38, 0.36]); ins.semilogx(ks, rat, "o-", ms=3, c="#d62728")
ins.axhline(B["analytic_superhubble_amplification"], c="k", ls="--", lw=0.8)
ins.set_xlabel("k |η_t|", fontsize=6); ins.set_ylabel("P_end/P_trans", fontsize=6); ins.tick_params(labelsize=6)
d.set_title("(d) E133: shear slope −6.00 (pred −6); test/tensor spectrum shape kept,\n"
            "super-Hubble amplitude ×2.2498 (analytic = numeric to 2e-7)", fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP25_overview.png"), dpi=150)
print("ok")
