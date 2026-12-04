"""Figure for CLAUDE-DNUM CP02: FIGURES/CLAUDE-DNUM-CP02_overview.png (data from DATA/E08, E10, E11)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e8, e10, e11 = D("E08_global_throughput.json"), D("E10_containment_kernel.json"), D("E11_thermal_qualification.json")
C1, C2, C3, C4, GR = "#0b7285", "#6741d9", "#c05621", "#2b8a3e", "#868e96"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 3, figsize=(11, 7.0))

# (a) Schwarzschild throughput: fixed local T vs fixed Tolman T
a = ax[0, 0]
x = np.concatenate([np.linspace(2.0005, 3, 600), np.geomspace(3, 1e3, 600)])
loc = np.where(x < 3, 4 * x * (x - 2), 108 * (1 - 2 / x) ** 2)
a.plot(x - 2, loc, color=C1, lw=1.6, label="fixed local T (NEON A2)")
rows = e8["E08-A"]["rows"]
a.plot([r["x"] - 2 for r in rows], [r["P_inf_norm_numeric"] for r in rows], "o", ms=3, color=C1, label="numerical capture map")
for R, ls in [(5, "--"), (10, ":")]:
    g = np.sqrt(1 - 2 / x)
    Tl = np.minimum(R, 1 / g)
    frac = np.where(x < 3, 1.0, 27 * (1 - 2 / x) / x ** 2)
    a.plot(x - 2, 4 * x * x * frac * g * g * Tl ** 4, ls, color=C2, lw=1.2, label=f"fixed Tolman T, T_max = {R}T∞")
a.axhline(108, color=GR, lw=0.8); a.axhline(112, color=C3, lw=0.8, ls="-.")
a.text(3, 135, "112π: static bound, local T", color=C3, fontsize=7)
a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(0.1, 3e3); a.set_xlim(5e-4, 1e3); a.axvline(1, color=GR, lw=0.5, ls=":"); a.text(1.1, 1.5e3, "photon sphere", fontsize=6.5, color=GR)
a.set_xlabel("(r − 2r_g)/r_g  — static Schwarzschild radiator"); a.set_ylabel("P∞ / (π σT⁴ r_g²)")
a.set_title("(a) Captured Killing power", fontsize=9, loc="left"); a.legend(fontsize=6.3, frameon=False, loc="lower right")

# (b) Kerr ISCO class split
b = ax[0, 1]
labs = ["Class I\n(from ∞)", "Class II\n(E>0)", "E ≤ 0\n(Penrose)", "escaping"]
keys = ["classI", "classII", "negE", "escaping"]
for k, (fr, col, off) in enumerate([("circular", C1, -0.2), ("zamo", C2, 0.2)]):
    v = [e8["E08-E"][fr][f"Pi_{kk}_sr"] for kk in keys]
    b.bar(np.arange(4) + off, v, 0.38, color=col, label={"circular": "ISCO orbiter", "zamo": "ZAMO"}[fr])
b.set_xticks(range(4)); b.set_xticklabels(labs, fontsize=7); b.set_ylabel("projected solid angle (sr)")
b.set_title("(b) a = 0.998 ISCO: captured étendue by class", fontsize=9, loc="left"); b.legend(fontsize=7, frameon=False)
b.text(1.6, 2.6, f"g_max (captured) = {e8['E08-E']['circular']['g_max_captured']:.3f}", fontsize=7)

# (c) containment kernel
c = ax[0, 2]
ee = np.array(e10["r_edges"]); ee[0] = 1.0632 + 1e-3     # first bin starts at the horizon cutoff
edges, w = ee[:-2], np.diff(ee[:-1])
runs = {(r["flow"] if isinstance(r["flow"], str) else "shell", round(r["theta_e"], 2), r["seed"]): r for r in e10["runs"]}
kh = np.array(runs[("zamo_static", 8.43, 11)]["K_r"])[:-1]; th = np.array(runs[("zamo_static", 8.43, 11)]["tau_r"])[:-1]
kr = np.array(runs[("rain", 8.43, 11)]["K_r"])[:-1]
c.bar(edges, kh / w, w, align="edge", color=C3, alpha=0.8, label="held gas, Θ=8.43 (leakage per unit r)")
c.bar(edges, kr / w, w, align="edge", color=C1, label="rain, Θ=8.43")
c.set_yscale("log"); c.set_xlim(1.06, 1.24)
c.set_xlabel("r / r_g (inside r_ISCO = 1.237)"); c.set_ylabel("dK/dr")
c.set_title("(c) Where scattering gas matters", fontsize=9, loc="left"); c.legend(fontsize=6.5, frameon=False)

# (d) escaping spectra
d = ax[1, 0]
for key, col, lab in [("rain|theta=8.43", C1, "rain, Θₑ=8.43"), ("zamo_static|theta=8.43", C3, "held gas, Θₑ=8.43"),
                      ("rain|theta=0.00", GR, "rain, cold")]:
    s = e10["spectra"][key]
    h = np.array(s["log10_eV_hist"], float); h /= h.sum()
    d.step(s["log10_eV_mid"], h, where="mid", color=col, label=lab)
d.axvline(np.log10(83), color=C2, ls=":", lw=1); d.text(np.log10(83) + 0.05, 0.065, "NEON 83 eV", color=C2, fontsize=7)
d.axvspan(np.log10(300), np.log10(2000), color="#eee", zorder=0); d.text(2.5, 0.058, "0.3–2 keV", fontsize=7, color=GR)
d.set_xlabel("log₁₀ photon energy at infinity (eV)"); d.set_ylabel("fraction of escaping power")
d.set_title("(d) Escaping spectra (300 K emitter)", fontsize=9, loc="left"); d.legend(fontsize=6.5, frameon=False, loc="upper left", bbox_to_anchor=(0.36, 1.0))

# (e) thermal matched workload
e = ax[1, 1]
C = e11["E11-C"]
items = [("fixed shed\nG=2.2e4", C["fixed_shed_at_threshold_G2.2e4"]),
         ("thermostat\nG=2.2e4", C["ideal_thermostat_G2.2e+04_t30"]),
         ("thermostat+cap\nG=3.5e4", C["keep0.72_G3.5e+04_capped_recovery+thermostat"]),
         ("95% + cap\nG=1e6", C["keep0.95_G1.0e+06_capped_recovery"]),
         ("thermostat+cap\nG=1e6", C["keep0.95_G1.0e+06_capped_recovery+thermostat"])]
e.bar(range(len(items)), [100 * v["fault_work_fraction"] for _, v in items], color=[C1, C2, C2, C4, C2])
for i, (_, v) in enumerate(items):
    e.text(i, 100 * v["fault_work_fraction"] + 1, f"{v['peak_Te']:.1f} K", ha="center", fontsize=6.5)
e.set_xticks(range(len(items))); e.set_xticklabels([k for k, _ in items], fontsize=6, rotation=30, ha="right")
e.set_ylabel("work delivered during fault (%)"); e.set_ylim(0, 112)
e.set_title("(e) 0.5 AU fault: work at Te ≤ 390 K", fontsize=9, loc="left")

# (f) sensitivities
f = ax[1, 2]
S = e11["E11-D"]
names = [("ε_r fault", "dPeak_per_10pct_eps_fault"), ("radiator area", "dPeak_per_10pct_A_r"),
         ("baffle leak", "dPeak_per_10pct_leak_fault"), ("C_e", "dPeak_per_10pct_C_e"),
         ("C_r", "dPeak_per_10pct_C_r"), ("+10 s delay", "dPeak_per_10s_response")]
vals = [S[k] for _, k in names]
f.barh(range(len(names)), vals, color=[C3 if v > 0 else C1 for v in vals])
f.set_yticks(range(len(names))); f.set_yticklabels([n for n, _ in names]); f.invert_yaxis()
f.axvline(0, color="k", lw=0.6); f.set_xlabel("Δ peak Te (K) per +10%")
f.set_title("(f) What the ground test must measure", fontsize=9, loc="left")

fig.tight_layout()
out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP02_overview.png")
fig.savefig(out, dpi=180)
print("wrote", out)
