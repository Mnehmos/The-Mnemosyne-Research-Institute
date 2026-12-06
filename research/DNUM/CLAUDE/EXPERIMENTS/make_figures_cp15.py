"""CP15 overview figure from DATA/E74, E75, E76, E79 JSON."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e74, e75, e76, e79 = D("E74_dec_mass_redshift.json"), D("E75_spin_equilibrium_audit.json"), D("E76_thermal_audit_and_full_band.json"), D("E79_lens_link_propagation.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]; L = np.linspace(0.01, 60, 400)
for C, col, lab in [(0.8, "k", "E67 sharp bound, p_r = 0, C = 0.8 (DEC continuum)")]:
    a.semilogy(L, C * (np.exp(L) * np.sqrt(1 - C))**(2 * (1 - C) / C), color=col, lw=1.2, label=lab)
cols = plt.cm.viridis(np.linspace(0, 0.9, 8))
for i, w in enumerate([0.0, -0.5, -0.8, -0.9, -0.95, -0.98, -0.99, -0.995]):
    pts = [(v["lnD"], v["twoM_over_Rc"]) for k, v in e74["A_tension_family"].items() if v["w"] == w]
    pts.sort(); a.semilogy([p[0] for p in pts], [p[1] for p in pts], "o-", color=cols[i], ms=4, label=f"DEC construction, w = {w}")
a.set_xlim(0, 60); a.set_ylim(0.5, 1e14); a.set_xlabel("ln D"); a.set_ylabel("2M/R_c")
a.set_title("(a) E74: radial tension (w < 0) under the DEC\nD grows without bound at 2M/R_c ≲ 35 (points beyond ln D = 60 not shown)", fontsize=9)
a.legend(fontsize=6, loc="upper left")
b = ax[0, 1]
for m, col, lab in [("rev", "C0", "Ω_F = Ω_H (reversible)"), ("isco", "C2", "Ω_F = Ω_ISCO (disk-coupled)"), ("bz", "C3", "Ω_F = Ω_H/2 (BZ-like)")]:
    cv = np.array([p for p in e75["C_eta_of_a"][m]["curve"] if p[1] is not None and not np.isnan(p[1])])
    b.plot(cv[:, 0], cv[:, 1], color=col, label=f"constant a*, {lab}")
    if m in e75["D_best_cycle_grid"]:
        g = e75["D_best_cycle_grid"][m]; b.plot([g["a2"]], [g["eta"]], "*", color=col, ms=11)
b.plot([0.998, 0.998], [e75["B_E70_diagnosis"]["rev"]["E70_efficiency"], e75["B_E70_diagnosis"]["bz"]["E70_efficiency"]], "x", color="r", ms=9, label="E70 (J balanced, a* not restored)")
b.axhline(0.43, color="gray", ls=":", lw=0.8); b.text(0.30, 0.445, "Li & Paczyński 2000 (~43 %, snippet)", fontsize=7, color="gray")
b.set_xlabel("a*"); b.set_ylabel("energy exported / rest mass accreted"); b.set_ylim(0, 1.02)
b.set_title("(b) E75: spin-equilibrium efficiency (lines: continuous; stars: best finite cycle)", fontsize=9); b.legend(fontsize=6.5, loc="upper left")
c = ax[1, 0]; T = np.array(e76["T_grid"])
for k, col in [("P=1e+26|E63 MIR+FIR+submm", "C1"), ("P=1e+26|+NIR+optical (Gaia G)", "C0")]:
    c.loglog(T, e76["B_full_band"][k]["curve_pc"], color=col, label=k.split("|")[1])
c.set_xlabel("radiator temperature (K)"); c.set_ylabel("detection distance (pc), 10²⁶ W")
c.set_title("(c) E76: adding near-IR/optical removes the hot-end artefact;\n~28 K is the global minimum of this synthetic model", fontsize=9); c.legend(fontsize=7)
d = ax[1, 1]
for k, v in e79["A_finite_distance_exact"].items():
    ys = [float(q.split("=")[1]) for q in v["rows"]]; d.semilogx(ys, [w["ratio"] for w in v["rows"].values()], "o-", ms=4, label=f"nodes at {v['r_over_rs']:g} r_s")
d.axhline(1, color="gray", lw=0.7); d.set_xlabel("source offset y (Einstein units)"); d.set_ylabel("exact / weak-field magnification")
d.set_title("(d) E79: exact Schwarzschild antipodal-node gain vs thin-lens formula", fontsize=9); d.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP15_overview.png"), dpi=150)
print("ok")
