"""CP21 overview figure: (a) entropy-sink capacity by configuration (E102), (b) lifecycle-optimal rejection temperature (E103),
(c) kappa conjecture search vs 4/(5 ln 5) (E104, E105), (d) mode mixing with model M restored (E109)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
DONE104 = os.path.exists(os.path.join(ROOT, "DATA", "E104_kappa_conjecture_hybrid.json"))
d104 = D("E104_kappa_conjecture_hybrid.json") if DONE104 else None
d102, d103, d105, d109 = (D(f) for f in ["E102_entropy_sink_reconciliation.json", "E103_horizon_computing_lifecycle.json",
                                               "E105_collective_vs_test_particle.json",
                                               "E109_inheritance_inverse_problem.json"])
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
# (a) capacity in units of pi sigma T^4 r_g^2
a = ax[0, 0]
x = np.linspace(2.02, 40, 800); xo = x[x >= 3]; xi = x[x < 3]
a.loglog(xo, 108 * (1 - 2 / xo)**2, c="#1f77b4", lw=2, label="fixed local T: 108(1 − 2/x)²")
a.loglog(xo, 108 * np.ones_like(xo), c="#2ca02c", lw=2, label="fixed T∞ (Tolman), x ≥ 3: 108 (Class I)")
a.loglog(xi, 4 * xi**3 / (xi - 2), c="#2ca02c", lw=2, ls="--", label="fixed T∞, x < 3: 4x³/(x − 2)")
a.axhline(112, c="#1f77b4", ls=":", lw=1, label="fixed local T, global: 112 (CL-08)")
a.axvline(2.5, c="k", ls=":", lw=1)
a.plot([2.5, 2.5], [125, 142], "kv", ms=6, label="static DEC shell limit x = 5/2: 125 / 142")
for r in d102["C_kerr"]["rows"]:
    if r["a"] in (0.9, 0.998):
        a.plot(3.0, 108 * r["capacity_over_108pi"], "o", c="#d62728", ms=4)
a.plot([], [], "o", c="#d62728", ms=4, label="Kerr a = 0.9, 0.998 (isotropic bath)")
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
a.xaxis.set_major_locator(FixedLocator([2, 3, 5, 10, 20, 40])); a.xaxis.set_major_formatter(FixedFormatter(["2", "3", "5", "10", "20", "40"]))
a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel("radiator radius x = r/r_g"); a.set_ylabel("capacity / (πσT⁴r_g²)"); a.set_ylim(5, 600); a.legend(fontsize=6.3)
a.set_title("(a) E102: 108π is the Class I bound; Tolman T unbounded inside x = 3", fontsize=9)
# (b) T* vs effective areal mass
b = ax[0, 1]
rows = d103["D_optimal_temperature"]["rows"]
for fuel, col in zip(sorted({r["fuel"] for r in rows}), ["#8c564b", "#d62728", "#1f77b4", "#2ca02c", "#9467bd"]):
    rr = sorted([r for r in rows if r["fuel"] == fuel], key=lambda r: r["rho"] * (1 + r["L_over_tau"]))
    b.loglog([r["rho"] * (1 + r["L_over_tau"]) for r in rr], [r["T_star_K"] for r in rr], "o-", c=col, ms=3, label=fuel)
b.axhline(2.725, c="k", ls="--", lw=1, label="CMB 2.725 K")
b.set_xlabel("ρ(1 + L/τ)  (kg m⁻², radiator areal mass × replacements)"); b.set_ylabel("lifecycle-optimal T* (K)")
P = [r["P_best_horizon_beats_best_conventional"] for r in d103["C_lifecycle"]["rows"]]
Ps = [r["P_best_horizon_beats_best_conventional"] for r in d103["C_lifecycle"]["rows_speculative_thin_longlived"]]
b.text(0.06, 0.1, f"P(horizon wins): baseline max {max(P):.3f}; speculative max {max(Ps):.3f}", transform=b.transAxes, fontsize=7)
b.legend(fontsize=6.5, title="energy source", title_fontsize=6.5)
b.set_title("(b) E103: T* = [3ρ(1+L/τ)e/(εnσL)]^¼; sub-CMB helps only if T* < 2.7 K", fontsize=8.6)
# (c) kappa search
c_ = ax[1, 0]
fams = ["free", "tension", "pressure", "stiff"]
for i, fam in enumerate(fams):
    ks = [r["kappa_fine"] for r in d104["C_search"] if r["family"] == fam] if DONE104 else []
    c_.plot([i] * len(ks), ks, "o", c="#1f77b4", ms=6)
c_.axhline(4 / (5 * np.log(5)), c="#d62728", lw=1.5, label="single shell 4/(5 ln 5) = 0.4971")
c_.axhline(1 / (2 * np.sqrt(2)), c="k", ls=":", lw=1, label="proved lower bound 0.354")
c_.axhline(d105["C_boundary"]["0.0"]["kappa"], c="#2ca02c", ls="--", lw=1, label="collectively stable collisionless shells ≥ 0.773")
c_.set_xticks(range(len(fams))); c_.set_xticklabels([f + "\nenvelope" for f in fams], fontsize=8)
c_.set_ylabel("κ = M_p/(R_c ln D) found"); c_.legend(fontsize=7)
if DONE104:
    c_.set_title(f"(c) E104: shell–envelope–shell search, best κ = {d104['verdict']['best_found']:.4f} (no proof either way)", fontsize=8.6)
else:
    c_.text(1.5, 0.62, "E104 run 2 (corrected search)\nstill running at build time", ha="center", fontsize=9, color="#6b7785")
    c_.set_ylim(0.3, 0.85); c_.set_title("(c) κ hierarchy: proved 0.354 ≤ κ_DEC ≤ 0.497", fontsize=9)
# (d) mode mixing incl. model M
dd = ax[1, 1]
A = d109["A_asymptotic"]
for n, col in zip(["S", "W", "R", "M", "X"], ["#2ca02c", "#17becf", "#ff7f0e", "#9467bd", "#8c564b"]):
    r = A[n]["rows"]
    dd.loglog([q["k"] for q in r], [max(q["beta2"], 1e-20) for q in r], "o-", ms=3, c=col, label=n)
cm = A["comparison_E100_lowest_k"]["M"]
dd.plot(d109["A_asymptotic"]["M"]["rows"][0]["k"], cm["E100"], "k*", ms=10, label="E100 value, model M")
dd.set_xlabel("comoving k (bounce units)"); dd.set_ylabel("|β_k|² (exact asymptotic matching)"); dd.legend(fontsize=7, title="bounce model", title_fontsize=7)
dd.set_title("(d) E109: model M's low-k |β|² is genuine (E100-CAV)", fontsize=9.5)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP21_overview.png"), dpi=150)
print("ok")
