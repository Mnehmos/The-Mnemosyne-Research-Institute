"""Figure for CLAUDE-DNUM CP03: FIGURES/CLAUDE-DNUM-CP03_overview.png (data from DATA/E12-E16)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e12, e13, e14, e15, e16 = (D(f"E1{i}_{n}.json") for i, n in
                           [(2, "exact_static_bounds"), (3, "kerr_coupled_modes"), (4, "double_doppler"),
                            (5, "ballast_lifecycle"), (6, "recovery_control")])
C1, C2, C3, C4, GR = "#0b7285", "#6741d9", "#c05621", "#2b8a3e", "#868e96"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 3, figsize=(11, 7.0))

# (a) how much of the 4 pi Class II supremum finite static structures reach
a = ax[0, 0]
x = np.linspace(2.001, 2.999, 400)
a.plot(x, 4 * (x - 2) * (x - 3) ** 2 * (x + 6) / x ** 2, color=C1, lw=1.6, label="one opaque isotropic shell (any opaque stack)")
a.axhline(4, color=GR, lw=0.8); a.text(2.02, 4.12, "supremum 4π (tangential emitters at every x)", fontsize=6.5, color=GR)
a.axvspan(2.0, 2.5, color="#f3e3e3", zorder=0); a.text(2.03, 2.6, "DEC violated\n(static shell)", fontsize=6.5, color=C3)
a.axhline(1, color=C3, lw=0.8, ls="--"); a.text(2.55, 1.08, "DEC-allowed part of the supremum: 1π", fontsize=6.5, color=C3)
sel = e12["E12-E"]["angle_selective_shells_uniform"]
a2 = a.inset_axes([0.6, 0.38, 0.36, 0.3])
Ns = sorted(int(k) for k in sel)
a2.semilogx(Ns, [sel[str(n)]["classII_pi_units"] for n in Ns], "o-", ms=2.5, color=C2)
a2.axhline(4, color=GR, lw=0.6); a2.set_title("N angle-selective shells", fontsize=6); a2.tick_params(labelsize=5.5)
a.set_xlabel("shell radius x = r/r_g"); a.set_ylabel("Class II Killing power / (πσT⁴r_g²)")
a.set_ylim(0, 4.6); a.set_title("(a) Static Class II: supremum vs. structures", fontsize=9, loc="left")
a.legend(fontsize=6.3, frameon=False, loc="upper left", bbox_to_anchor=(0.3, 0.86))

# (b) Kerr Class I ceiling
b = ax[0, 1]
rows = e13["E13-E"]["rows"]
sp = [float(k.split("=")[1]) for k in rows]
b.plot(sp, [rows[k]["classI_ceiling_pi_units"] for k in rows], "o-", color=C1, label="shadow area averaged over inclination")
b.plot(sp, [4 * rows[k]["A_shadow_pole"] / np.pi for k in rows], "s--", ms=3, color=C2, label="pole-on")
b.plot(sp, [4 * rows[k]["A_shadow_equator"] / np.pi for k in rows], "^--", ms=3, color=C3, label="edge-on")
b.set_xlabel("spin a*"); b.set_ylabel("Class I ceiling / (πσT⁴r_g²)")
b.set_title("(b) Class I ceiling for g ≤ 1 emitters (Kerr)", fontsize=9, loc="left"); b.legend(fontsize=6.5, frameon=False)
b.text(0.02, 96.6, "a*=0.998: 95.8π (−11%)", fontsize=7)

# (c) station response by mode
c = ax[0, 2]
M = e13["E13-C"]["modes"]
names = [("pure_positive", "E>0 only"), ("torque_balanced", "torque-\nbalanced"), ("constant_mass", "constant\nmass"), ("pure_penrose", "pure\nPenrose")]
xx = np.arange(len(names))
c.bar(xx - 0.2, [M[k]["net_L_hole"] for k, _ in names], 0.38, color=C1, label="L̇ into hole")
c.bar(xx + 0.2, [M[k]["station_mu_dl"] for k, _ in names], 0.38, color=C3, label="μ·dl of a self-powered station")
c.axhline(0, color="k", lw=0.6); c.set_xticks(xx); c.set_xticklabels([n for _, n in names], fontsize=7)
c.set_ylabel("per unit local emission (σT⁴/π units)")
c.set_title("(c) ISCO radiator modes: every mix raises l", fontsize=9, loc="left"); c.legend(fontsize=6.5, frameon=False, loc="lower left")

# (d) double Doppler
d = ax[1, 0]
for il, col, mk in [("inward_beam", C3, "o"), ("inward_lambertian", C2, "s"), ("isotropic", C1, "^")]:
    rr = [r for r in e14["runs"] if r["illum"] == il]
    d.loglog([r["gamma"] for r in rr], [r["X_out"] for r in rr], mk + "-", ms=3.5, color=col, label=f"MC: {il.replace('_', ' ')}")
g = np.geomspace(1, 9, 50); A = 1137.8
d.loglog(g[g > 1.5], A / (4 * g[g > 1.5] ** 2), "k:", lw=1, label="NEON A/(4γ²)")
d.set_xlabel("bulk inflow Lorentz factor γ (ZAMO frame)"); d.set_ylabel("mean energy gain of escaping photons")
d.set_title("(d) Velocity-selective filtering, Θₑ = 8.43", fontsize=9, loc="left"); d.legend(fontsize=6.3, frameon=False)

# (e) ablation depth
e = ax[1, 1]
r = e15["E15-D"]["rows"]["SgrA*_4.0e6"]
items = [("NEON: e⁻ thermal,\nNEON t", r["depth_neon_t_m"]), ("e⁻ thermal,\nexact t", r["depth_exact_t_m"]),
         ("ion T=1e11 K", r["depth_ion_Ti=1e+11_m"]), ("ion T=1e12 K", r["depth_ion_Ti=1e+12_m"]),
         ("ram 0.1c", r["depth_ram_vrel=0.1c_m"]), ("ram 0.3c", r["depth_ram_vrel=0.3c_m"])]
e.bar(range(len(items)), [v for _, v in items], color=[GR, C1, C2, C2, C3, C3]); e.set_yscale("log")
e.set_xticks(range(len(items))); e.set_xticklabels([k for k, _ in items], fontsize=6, rotation=30, ha="right")
e.set_ylabel("ablated depth during plunge (m)"); e.set_title("(e) Sgr A* ballast ablation, n = 10⁷ cm⁻³", fontsize=9, loc="left")

# (f) recovery law: work vs margin
f = ax[1, 2]
grid = e16["grid"]
for kp, col in [(2e4, C1), (2e5, C2), (2e6, C3)]:
    for ge, ls in [(0.0, "-"), (0.1, "--")]:
        rr = [q for q in grid if q["kp"] == kp and q["noise"] == 1.0 and q["g_err"] == ge]
        f.plot([q["margin"] for q in rr], [q["peak_max"] for q in rr], ls, marker="o", ms=2.5, color=col,
               label=f"k_p={kp:.0e}" + (", Ĝ +10%" if ge else ""))
f.axhline(390, color="k", lw=0.6); f.set_xlabel("margin ΔT (K), sensor noise 1 K rms"); f.set_ylabel("worst peak Te (K)")
f2 = f.twinx(); rr = [q for q in grid if q["kp"] == 2e5 and q["noise"] == 1.0 and q["g_err"] == 0.0]
f2.plot([q["margin"] for q in rr], [100 * q["fault_work"] for q in rr], "k:", lw=1); f2.set_ylabel("fault-window work (%) — dotted", fontsize=7)
f2.axhline(75, color=C4, lw=0.8); f2.text(2.6, 75.6, "NEON acceptance ≥ 75%", fontsize=6.5, color=C4); f2.set_ylim(55, 80)
f.set_title("(f) NEON recovery law at G = 22 kW/K", fontsize=9, loc="left"); f.legend(fontsize=5.6, frameon=False, loc="lower left")

fig.tight_layout()
out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP03_overview.png")
fig.savefig(out, dpi=180)
print("wrote", out)
