"""CP18 overview figure: (a) calibration certificate band for CL-127; (b) E85 integrated design space (fuel vs infrastructure mass)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
k = np.sqrt(2) / 4; c1 = 2 * np.sqrt(2) - 2 * k
def band(x, nb=20001):
    s = np.sqrt(1 - x); s3 = s**3
    bmax = (3 * np.sqrt(2) / 2) / s - 1 / s**2 + (np.sqrt(2) / 8) * x / s3
    be = np.linspace(0, bmax, nb)
    B1 = -be - k * x / (2 * s3) + c1 / s; B2 = -be + 3 * k * x / (2 * s3) + c1 / s - 2 / s**2; Cq = (2 * k * x / s3) * be
    ok = ((B1 >= 0) | (B1**2 <= Cq + 1e-15)) & ((B2 >= 0) | (B2**2 <= Cq + 1e-15))
    return be[ok].min(), be[ok].max(), bmax
xs = np.concatenate([np.linspace(0, 0.98, 197), 1 - np.logspace(np.log10(0.02), -4, 40)])
lo, hi, bm = np.array([band(x) for x in xs]).T
beta = bm - 1
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
a = ax[0]
a.fill_between(xs, lo, hi, color="#aed6f1", label="admissible −b′(x) (k = √2/4)")
a.plot(xs, beta, "k-", lw=1.4, label="certificate: −b′ = β_max − 1")
a.plot([0.5], [0.25], "o", c="#c0392b", label="pinch: x = ½, −b′ = ¼ (stiff equality)")
a.axvline(7 / 8, color="#888", ls=":", lw=1); a.text(0.885, 0.05, "x = 7/8", fontsize=7, color="#555")
a.set_yscale("log"); a.set_ylim(1e-2, 1e3); a.set_xlim(0, 0.9999)
a.set_xlabel("x = 2m/r"); a.set_ylabel("−b′(x)")
a.set_title("(a) CL-127 calibration certificate Φ = −(√2/4) z/√(1−x) + b(x)", fontsize=9.5); a.legend(fontsize=7, loc="upper left")
d = json.load(open(os.path.join(ROOT, "DATA", "E85_industrial_network_optimizer.json")))
b = ax[1]
cols = {"stellar": "#d68910", "fusion": "#2e86c1", "accretion": "#c0392b", "spin": "#8e44ad"}
for key, v in d["summary"].items():
    src, place = key.split("/")
    b.scatter(v["best"]["infra_kg"], v["best"]["fuel_kg_yr"], s=70, c=cols[src], marker="o" if place == "central" else "s", edgecolor="k", lw=0.5,
              label=f"{src}/{place}")
fr = np.array([(f_, i_) for (f_, i_, s_, p_, D_) in d["front_fuel_vs_infra"]])
b.plot(fr[:, 1], fr[:, 0], "k--", lw=1, label="fuel–infrastructure Pareto front")
b.axvline(d["deep_computing"]["pareto_trades"]["min_aperture_mass_kg"], color="#7f8c8d", ls=":", lw=1)
b.text(d["deep_computing"]["pareto_trades"]["min_aperture_mass_kg"] * 0.4, 3e17, "deep computing\n(aperture mass)", fontsize=7, ha="right", color="#555")
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(1e22, 1e41)
b.set_xlabel("infrastructure mass [kg]"); b.set_ylabel("fuel [kg/yr]")
b.set_title("(b) Integrated optimizer: best of each architecture", fontsize=9.5); b.legend(fontsize=6.5, ncol=2)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP18_overview.png"), dpi=160); print("ok")
