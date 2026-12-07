"""CP34 figures (computed from DATA/*.json).
FIGURES/CLAUDE-DNUM-CP34_overview.png: (a) E219 instantaneous bias / barrier vs (t - t_c)/tau; (b) E223 lighter-vacuum fraction vs
time for ORIG / DEG / LATE / DAMP / SYM; (c) E224 static radiation force (both incidences) with E225 directly simulated values;
(d) E221 near-Nariai T_inf sqrt(delta) and comoving proper time vs delta.
FIGURES/CLAUDE-DNUM-CP34_qgc_qos.png: (a) E220 F(r) with r_b, r_-, r_m for three masses; (b) E226 annealing outcomes (component
structure and the QGC-style finite diameter)."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")
A = D("E219_222_principal_audits.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]; R = A["E219"]["rows"]
a.semilogy([r["dt_over_tau"] for r in R], [r["rel"] for r in R], "o-", ms=3)
a.set_xlabel("(t - t_c) / tau_Q"); a.set_ylabel("[V(s+) - V(s-)] / barrier  (> 0: lighter vacuum lower)")
a.set_title("(a) E219: the committed E214 potential favoured the lighter vacuum\nduring the quench (principal's discovery confirmed)", fontsize=8)
a = ax[0, 1]; S = D("E223_degenerate_selection.json")["summary"]
for k, c in (("ORIG", "#d62728"), ("DEG", "#1f77b4"), ("LATE", "#2ca02c"), ("DAMP", "#9467bd"), ("SYM", "gray")):
    tr = np.array(S[k]["traj"]); a.plot(tr[:, 0], tr[:, 1], c=c, label={"ORIG": "original (biased)", "DEG": "exactly degenerate", "LATE": "asymmetry after formation",
                                                                    "DAMP": "degenerate + radiation damped (t_f'+30)", "SYM": "symmetric control"}[k])
a.axhline(0.5, c="k", lw=0.5); a.set_xlabel("t - t_f'"); a.set_ylabel("fraction in the lighter vacuum (8 seeds x mirror)"); a.legend(fontsize=6.5)
a.set_title("(b) E223: selection survives exact degeneracy and late asymmetry;\nit stops when radiation is removed", fontsize=8)
a = ax[1, 0]; e = D("E224_wall_scattering.json"); G = [r for r in e["rows"] if "F_R" in r]
x = [r["w2_over_mR2"] for r in G]; a.plot(x, [r["F_L"] for r in G], "-", label="F, incidence from the lighter side")
a.plot(x, [r["F_R"] for r in G], "-", label="F, incidence from the heavier side")
for r in D("E225_wall_acceleration.json")["runs"]:
    if r["side"] in ("L", "R") and r["A"] == 0.3:
        a.plot(r["w2"] / e["mR2"], r["F"] * r["ratio"], "o" if r["side"] == "L" else "s", c="k", ms=5)
a.axhline(0, c="k", lw=0.5); a.set_xlabel("w^2 / m_heavy^2"); a.set_ylabel("force toward the heavier vacuum (unit amplitude)")
a.legend(fontsize=6.5, title="points: E225 direct simulation", title_fontsize=6.5)
a.set_title("(c) E224/E225: radiation from either side pushes the wall toward the heavier vacuum\n(established mechanism; Romanczukiewicz 2017, principal-reported)", fontsize=8)
a = ax[1, 1]; T = A["E219"] and A["E221"]; tab = T["table"]
dl = [float(k) for k in tab]; a.semilogx(dl, [tab[k]["T_sqrt_delta"] for k in tab], "o-", label="T_inf sqrt(delta) = band proper width W (H = 1)")
a.axhline(math.pi / math.sqrt(3), c="#d62728", ls=":", label="pi/sqrt3")
t2 = a.twinx(); tr = T["tau_region"]; t2.semilogx(tr["delta"], tr["tau"], "s--", c="#2ca02c", label="comoving proper time across [r_N/2, 2r_N]")
t2.set_ylabel("proper time"); a.set_xlabel("delta = 3 (MH)^{2/3} - 1"); a.set_ylabel("T_inf sqrt(delta)")
a.legend(fontsize=6.5, loc="lower left"); t2.legend(fontsize=6.5, loc="upper right")
a.set_title("(d) E221: coordinate range diverges, proper width stays finite,\nproper time grows as ln(1/delta)/sqrt3", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP34_overview.png"), dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
a = ax[0]; r = np.linspace(0.02, 3, 2000)
for M, rb, c in ((1.0, 0.15, "#1f77b4"), (1.0, 0.35, "#ff7f0e"), (1.0, 0.55, "#2ca02c")):
    Ac = 2 * M * rb**3; F = 1 - 2 * M / r + Ac / r**4; rm = (2 * Ac / M)**(1 / 3)
    a.plot(r, F, c=c, label=f"r_b = {rb} M"); a.axvline(rb, c=c, ls=":"); a.axvline(rm, c=c, ls="--", lw=0.7)
a.axhline(0, c="k", lw=0.5); a.axhline(1, c="gray", lw=0.5); a.set_ylim(-3, 3); a.set_xlabel("r / M"); a.set_ylabel("F(r)")
a.legend(fontsize=7); a.set_title("E220: F(r_b) = 1, F decreasing to r_m = 4^{1/3} r_b (dashed):\nr_b < r_- <= 4^{1/3} r_b whenever horizons exist (principal's proof)", fontsize=8)
a = ax[1]; q = D("E226_227_qgc_crosschecks.json")["E226"]
from collections import Counter
cnt = Counter(tuple(r["sizes"]) for r in q["runs"]); items = sorted(cnt.items(), key=lambda z: -z[1])[:10]
a.barh([" + ".join(map(str, k)) for k, _ in items], [n for _, n in items], color=["#2ca02c" if k == (12,) else "#d62728" for k, _ in items])
a.invert_yaxis(); a.set_xlabel("runs (of 100)"); a.set_ylabel("cycle sizes of the annealed graph")
a.set_title("E226: degree-only 'graphity' annealing (QGC66 reimplemented): one 12-ring in 53/100;\n47 end as disjoint cycles (QGC's finite diameter reports these as 2–4)", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP34_qgc_qos.png"), dpi=150); plt.close(fig)
print("ok")
