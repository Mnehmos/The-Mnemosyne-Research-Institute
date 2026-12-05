"""Render CLAUDE-DNUM CP01 figures from DATA/*.json (no new computation)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
FIG = os.path.join(ROOT, "FIGURES")
os.makedirs(FIG, exist_ok=True)
INK, MUTED, A1, A2, A3 = "#1f2933", "#7b8794", "#0b7285", "#c05621", "#5f3dc4"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})

e1 = D("E01_vacuum_transport.json")
e2 = D("E02_etendue_thermo.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))

# (a) asymptotic inclination of escaping inward rays, with the proven polar cap
f = e1["E01-F"]; cap = D("E01E_polar_cap_robust.json")["optimized"][0]   # v2 (v1 superseded, F01)
mu_cap = np.cos(np.radians(cap["cap_half_angle_deg"]))
ci = np.array(f["cos_inc"])
ax[0, 0].hist(ci, bins=48, range=(-1, 1), color=A1, alpha=0.85)
for s in (-1, 1):
    ax[0, 0].axvspan(s * mu_cap, s * 1, color=A2, alpha=0.12)
ax[0, 0].set_xlabel("cos(asymptotic inclination)")
ax[0, 0].set_ylabel("escaping inward rays (count)")
ax[0, 0].set_title(f"Polar blind zone: tight cap {cap['cap_half_angle_deg']:.4f}° (shaded)", fontsize=10)

# (b) best capture geometry vs radius
H = [h for h in e1["E01-H"] if h.get("a", 0.998) == 0.998]
for fr, col, lab in [("circular", A1, "circular-orbit frame"), ("zamo", A3, "ZAMO frame")]:
    hh = [h for h in H if h["frame"] == fr]
    r = [h["r"] for h in hh]
    ax[0, 1].plot(r, [h["Pi_best_sr"] for h in hh], "o-", color=col, label=f"best planar Π_cap, {lab}")
    if fr == "circular":
        ax[0, 1].plot(r, [h["Pi_best_infinity_connected_sr"] for h in hh], "s--", color=col, ms=4,
                      label="  … rays from past infinity only")
ax[0, 1].axhline(np.pi * np.sin(np.radians(14)) ** 2, color=A2, ls=":", label="NEON 14° cone: π sin²14°")
ax[0, 1].set_xscale("log"); ax[0, 1].set_xticks([1.237, 2, 3, 4, 6, 10, 20]); ax[0, 1].set_xticklabels(["ISCO", "2", "3", "4", "6", "10", "20"]); ax[0, 1].minorticks_off(); ax[0, 1].set_xlabel("r / r_g  (a = 0.998, equatorial)")
ax[0, 1].set_ylabel("captured projected solid angle (sr)")
ax[0, 1].legend(fontsize=7.5, frameon=False); ax[0, 1].set_title("Capture étendue per unit radiator area", fontsize=10)

# (c) transport
p = os.path.join(ROOT, "DATA", "E01T_scattering_transport.json")
if os.path.exists(p):
    t = D("E01T_scattering_transport.json")["runs"]
    sel = []
    for r in t:
        if r["seed"] == 11 and r["h_eps"] == 1e-3 and r["panels"] == 24 and not r["lambertian"]:
            lab = ("static ZAMO" if r["flow"] == "zamo_static" else "rain") + \
                  ("" if r["theta_e"] == 0 else f"\nΘe={r['theta_e']:.2f}")
            sel.append((lab, r["f_escape"], r["f_se"], r["flow"]))
    y = np.arange(len(sel))
    ax[1, 0].barh(y, [s[1] for s in sel], xerr=[s[2] for s in sel],
                  color=[A3 if s[3] == "rain" else A1 for s in sel])
    ax[1, 0].set_yticks(y); ax[1, 0].set_yticklabels([s[0] for s in sel], fontsize=7.5)
    ax[1, 0].set_xscale("log"); ax[1, 0].set_xlabel("escaping / launched Killing power (ṁ₀ = 10⁻⁶)")
    ax[1, 0].axvline(1.505e-10, color=A2, ls=":", lw=1); ax[1, 0].axvline(6.96e-7, color=A2, ls=":", lw=1)
    ax[1, 0].set_title("Single-scatter leakage from the certified aperture (CP03 values dotted)", fontsize=10)

# (d) ring stability
p3 = os.path.join(ROOT, "DATA", "E03_ring_stability.json")
if os.path.exists(p3):
    r3 = [r for r in D("E03_ring_stability.json")["E03-A"] if r["mu_crit"]]
    N = np.array([r["N"] for r in r3]); mc = np.array([r["mu_crit"] for r in r3])
    ax[1, 1].loglog(N, mc, "o", color=A1, label="linear stability, this work")
    NN = np.logspace(np.log10(7), np.log10(220), 50)
    ax[1, 1].loglog(NN, 2.299 / NN ** 3, color=A2, ls="--", label="2.299 / N³ (CP01 / NEON)")
    ax[1, 1].set_xlabel("ring members N"); ax[1, 1].set_ylabel("critical m / M")
    ax[1, 1].legend(frameon=False, fontsize=8); ax[1, 1].set_title("Maxwell-ring stability boundary", fontsize=10)

fig.tight_layout()
fig.savefig(os.path.join(FIG, "CLAUDE-DNUM-CP01_overview.png"), dpi=200)
print("wrote figure")
