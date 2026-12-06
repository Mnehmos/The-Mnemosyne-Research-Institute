"""CP20 overview figure: (a) kappa hierarchy, (b) host-mass entropy sinks, (c) replacement-adjusted lifecycle, (d) bounce models."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
d87, d94, d95, d97, d98, d100 = (D(f) for f in ["E87_cavity_radius_coefficient.json", "E94_kappa_shell_towers.json", "E95_stability_restricted_classes.json",
                                                 "E97_replacement_adjusted_lifecycle.json", "E98_host_mass_entropy_sinks.json", "E100_transfer_operators_identifiability.json"])
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
a = ax[0, 0]
Ds = np.linspace(1.02, 5, 200); a.plot(np.log(Ds), (1 - 1 / Ds) / np.log(Ds), c="#1f77b4", lw=2, label="single DEC shell (D ≤ 5)")
xs = np.array([r["x"] for r in d95["B_thin_shell"]["rows"] if r["causal_stable_exists"]])
lim = d95["B_thin_shell"]["causal_stable_DEC_limit"]
Dst = np.linspace(1.02, lim["D"], 100); a.plot(np.log(Dst), (1 - 1 / Dst) / np.log(Dst), c="#2ca02c", lw=4, alpha=0.5, label=f"causal-stable shells (2m/R ≤ {lim['x']:.3f})")
tw = [r for r in d94["B_towers"] if r["kappa"] and r["kappa"] < 3]
a.plot([r["lnD"] for r in tw], [r["kappa"] for r in tw], "s--", c="#ff7f0e", ms=5, label="shell towers (≤ 5 shells)")
sm = [r for r in d87["B_full_GR_search"] if "ratio_fine" in r]
a.plot([r["lnD"] for r in sm], [r["ratio_fine"] for r in sm], "D", c="#9467bd", label="smooth DEC configurations (E87)")
a.axhline(1 / (2 * np.sqrt(2)), c="k", ls=":", lw=1, label="proved κ ≥ 0.354")
a.axhline(d87["A_weak_field_LP"]["richardson_limit"], c="#9467bd", ls="-.", lw=1, label="weak-field smooth 0.904")
a.set_xlabel("ln D"); a.set_ylabel("κ = M_p/(R_c ln D)  (geometrized)"); a.set_ylim(0.3, 1.3); a.legend(fontsize=6.5)
a.set_title("(a) κ_DEC ≤ 0.497 (shell); causal-stable shells ≥ 0.652", fontsize=9.5)
b = ax[0, 1]
rows = d98["D_host_mass"]; M = [r["M_Msun"] for r in rows]
for T, col in ((300, "#d62728"), (1000, "#ff7f0e"), (2000, "#bcbd22")):
    b.loglog(M, [max(r[f"hidden_fraction_T{T}"], 1e-16) for r in rows], c=col, label=f"hidden fraction, radiators ≤ {T} K")
b.set_ylim(1e-15, 3); b.set_xlabel("black-hole mass (M☉)"); b.set_ylabel("fraction of 1.1×10²⁶ W hidden (enclosure bound)")
b2 = b.twinx(); b2.loglog(M, [r["T_required_K"] for r in rows], "k--", lw=1, label="T∞ required for full hiding")
pr = d98["C_enclosure_bound"]["PR05_table_vs_bound"]; b2.loglog([r["M_Msun"] for r in pr], [r["PR05_T"] for r in pr], "k^", ms=5, label="PR05.4 extrapolation")
b2.set_ylabel("temperature (K)"); b.legend(fontsize=6.5, loc="lower right"); b2.legend(fontsize=6.5, loc="upper right")
b.set_title("(b) E98: P ≤ 108πσT⁴(GM/c²)²; full hiding at 300 K needs M ≥ 1.8×10⁷ M☉", fontsize=9)
c_ = ax[1, 0]
s = d97["correlated"]["summary_Mearth"]; arch = list(s)
p50 = [s[k]["total"]["p50"] for k in arch]; lo = [s[k]["total"]["p5"] for k in arch]; hi = [s[k]["total"]["p95"] for k in arch]
c_.errorbar(range(len(arch)), p50, yerr=[np.array(p50) - lo, np.array(hi) - p50], fmt="o", c="#d62728", capsize=3, label="E97 total (median, 5–95 %)")
prs = d97["PR05_3_check"]["PR05_sums"]; c_.plot(range(len(arch)), [prs[k] for k in arch], "k^", label="PR05.3 sum of medians")
c_.set_xticks(range(len(arch))); c_.set_xticklabels([k.replace("_", "\n") for k in arch], fontsize=7); c_.set_yscale("log")
c_.set_ylabel("1 Gyr lifecycle mass (M⊕)"); c_.legend(fontsize=7)
c_.set_title("(c) E97: acquired + net replacement + manufactured, per draw", fontsize=9.5)
dd = ax[1, 1]
for n, col in zip(d100["A_transfer"], ["#2ca02c", "#17becf", "#ff7f0e", "#9467bd", "#8c564b"]):
    r = d100["A_transfer"][n]["rows"]
    dd.loglog([x["k"] for x in r], [max(x["beta2"], 1e-20) for x in r], "o-", ms=3, c=col, label=n)
dd.set_xlabel("comoving k (bounce units)"); dd.set_ylabel("|β_k|²"); dd.legend(fontsize=7, title="bounce model", title_fontsize=7)
dd.set_title("(d) E100: mode mixing differs by bounce; det T_k = 1 in all", fontsize=9.5)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP20_overview.png"), dpi=150)
print("ok")
