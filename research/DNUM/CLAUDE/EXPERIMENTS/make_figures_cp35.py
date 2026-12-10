"""CP35 figures (computed from DATA/*.json).
FIGURES/CLAUDE-DNUM-CP35_overview.png: (a) E229 total equilibrium integrand vs ω (exact; E224 points); (b) E232 lighter fraction
under RICH / SINK / NARROW sink / DAMP; (c) E230 3D quantum ΔP(T) with asymptotic forms; (d) E234 disc radii vs time.
FIGURES/CLAUDE-DNUM-CP35_qgc.png: (a) E238 classical vs quantum fragmentation N = 6..40; (b) E238d finite-J fragmentation (N = 6);
(c) E239 P_frag(t/K = 100) for bosons and fermions, N = 6, 7, 8."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")
A = D("E229_231_thermal_and_errata.json"); e224 = D("E224_wall_scattering.json")
mL, mH = A["E229"]["mL"], A["E229"]["mH"]
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]; w = np.linspace(mL * 1.0001, 6, 800)
tot = (np.sqrt(np.maximum(w * w - mL**2, 0)) - np.sqrt(np.maximum(w * w - mH**2, 0))) / (math.pi * w)
a.plot(w, tot, label="exact: (k_L - k_R)/(π ω)  (k_L below m_H)")
pts = [(math.sqrt(r["w2"]), (r["F_L"] / r["kL"] + (r["F_R"] / r["kR"] if "F_R" in r else 0)) / (math.pi * math.sqrt(r["w2"]))) for r in e224["rows"]]
a.plot(*zip(*pts), "o", ms=3, c="k", label="E224 scattering rows (F_L/k_L + F_R/k_R)")
a.axvline(mH, c="gray", ls=":"); a.axvline(A["E229"]["cutoff_omega"], c="#d62728", ls="--", label="E224 cutoff √6 m_H")
a.set_xlabel("ω"); a.set_ylabel("dP/(T dω), both baths"); a.legend(fontsize=6.5)
a.set_title(f"(a) E229: reflection cancels; full ΔP/T = (m_H-m_L)/2 = {A['E229']['full_P_over_T']:.4f};\ncutoff {A['E229']['cutoff_P_over_T']:.4f}; E224 trapezoid {A['E229']['E224_truncated']:.4f}", fontsize=8)
a = ax[0, 1]; e = D("E232_radiation_only_removal.json")
for k, c, lab in (("RICH", "#1f77b4", "radiation kept (= E223 DEG)"), ("SINK", "#2ca02c", "bulk radiation removed, walls untouched"), ("DAMP", "#9467bd", "uniform damping (CP34)")):
    tr = np.array(e["summary"][k]["traj"]); a.plot(tr[:, 0], tr[:, 1], c=c, label=lab)
if "posthoc" in e:
    tr = np.array(e["posthoc"]["NARROW"]["traj"]); a.plot(tr[:, 0], tr[:, 1], c="#2ca02c", ls="--", label="narrow sink (perturbs walls 6 %)")
a.axhline(0.5, c="k", lw=0.5); a.axvline(30, c="gray", ls=":"); a.set_xlabel("t - t_f'"); a.set_ylabel("lighter-vacuum fraction (8 seeds × mirror)")
a.legend(fontsize=6.5); a.set_title("(b) E232: selection survives radiation-only removal;\nthe CP34 freeze came from damping the walls (H35-1 falsified as registered)", fontsize=8)
a = ax[1, 0]; tb = A["E230"]["table"]["3"]; T = np.array([r["T"] for r in tb]); dP = np.array([r["dP"] for r in tb])
lnab = 2 * math.log(4 * math.pi) - 2 * 0.5772156649015329 + 1.5
TT = np.logspace(-1.3, 2, 200)
lead = (mH**2 - mL**2) * TT**2 / 24; two = lead - (mH**3 - mL**3) * TT / (12 * math.pi)
three = two + (mL**4 * (np.log(mL**2 / TT**2) - lnab) - mH**4 * (np.log(mH**2 / TT**2) - lnab)) / (64 * math.pi**2)
a.loglog(T[dP > 0], dP[dP > 0], "o", c="k", label="numerical P(m_L) - P(m_H), 3D free boson")
a.loglog(TT, lead, label="Δm² T²/24 (principal)"); a.loglog(TT[three > 0], three[three > 0], "--", label="+ T and log terms (post hoc)")
a.axhline(abs(A["E230"]["CW_vacuum_difference_mu1"]), c="#d62728", ls=":", label="|ΔV_CW| (μ = 1, scheme dependent)")
a.set_ylim(1e-10, 1e3); a.set_xlabel("T"); a.set_ylabel("ΔP"); a.legend(fontsize=6.5)
a.set_title("(c) E230: lighter phase has higher thermal pressure; Boltzmann-suppressed at T ≪ m;\none-loop vacuum difference dominates below T ≈ 0.6 (μ = 1)", fontsize=8)
a = ax[1, 1]
try:
    q = D("E233_234_2d_selection.json")
    for d in q["discs"]:
        c = {("light", 2.0): "#2ca02c", ("light", 1.0): "#ff7f0e", ("light", 0.5): "#1f77b4", ("heavy", 2.0): "#d62728"}[(d["kind"], d["Rf"])]
        tr = np.array(d["R_eff"]); a.plot(tr[:, 0], tr[:, 1] / q["Rc"], c=c, lw=1)
    for lab, c in (("light, R = 2R_c", "#2ca02c"), ("light, R = R_c", "#ff7f0e"), ("light, R = R_c/2", "#1f77b4"), ("heavy, R = 2R_c", "#d62728")): a.plot([], [], c=c, label=lab)
    a.axhline(1, c="k", lw=0.5); a.set_xlabel("t"); a.set_ylabel("R_eff / R_c"); a.legend(fontsize=6.5)
    a.set_title(f"(d) E234: 2D Langevin bath (η = 0.6, T = 2.5): R_c = σ/ΔP = {q['Rc']:.1f}\nlight domains above R_c grow; heavy domains shrink", fontsize=8)
except FileNotFoundError:
    a.text(0.5, 0.5, "E233/E234 not available", ha="center")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP35_overview.png"), dpi=150); plt.close(fig)

q = D("E238_239_qgc_fragmentation.json")
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
a = ax[0]; t = q["E238"]["table"]; Ns = sorted(int(k) for k in t)
a.plot(Ns, [t[str(n)]["classical_frag"] for n in Ns], "o-", ms=3, label="classical (uniform labeled)")
a.plot(Ns, [t[str(n)]["quantum_frag"] for n in Ns], "s-", ms=3, label="quantum weak-coupling (Perron)")
a.set_xlabel("N"); a.set_ylabel("fragmented probability"); a.legend(fontsize=7)
a.set_title("E238: cycle-partition reduction (formula = enumeration, N ≤ 20);\nN = 40: 0.69865 vs 0.70057 (principal CP10-A reproduced)", fontsize=8)
a = ax[1]; fc = q["E238d"]["finite_J"]
a.plot([r["J"] for r in fc], [r["frag_within_2regular"] for r in fc], "o-", label="fragmented fraction within 2-regular manifold")
a.plot([r["J"] for r in fc], [r["weight_2regular"] for r in fc], "s--", label="weight of 2-regular manifold")
a.axhline(q["E238d"]["perturbative"], c="#d62728", ls=":", label="perturbative limit 0.2389"); a.axhline(10 / 70, c="gray", ls=":", label="classical 10/70")
a.set_xlabel("J (transverse field)"); a.legend(fontsize=7)
a.set_title("E238d: full N = 6 model (2^15 states): the quantum enhancement is a weak-coupling\neffect, O(J²) corrections; at J = 0.5 the 2-regular manifold holds 11 %", fontsize=8)
a = ax[2]; tab = q["E239"]["table"]
for i, (st, mk) in enumerate((("boson", "o"), ("fermion", "s"))):
    for N, c in ((6, "#1f77b4"), (7, "#ff7f0e"), (8, "#2ca02c")):
        R = [r for r in tab if r["N"] == N and r["stats"] == st]
        a.plot([r["m"] + (0.08 if st == "fermion" else 0) for r in R], [r["P_100"] for r in R], mk + ("-" if st == "boson" else ":"), c=c, ms=4,
               label=f"N = {N}, {st}s")
a.set_xlabel("particle number m"); a.set_ylabel("P_frag at t/K = 100"); a.legend(fontsize=6.5, ncol=2)
a.set_title("E239: matter selects geometry through the fixed-graph hopping minimum;\nparticle statistics changes the outcome (e.g. N = 6, m = 3)", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP35_qgc.png"), dpi=150); plt.close(fig)
print("ok")
