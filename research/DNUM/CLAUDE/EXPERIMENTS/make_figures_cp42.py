#!/usr/bin/env python3
"""CP42 figures from DATA JSON. Output: FIGURES/CP42_*.png (Track B figure only if its data exist)."""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D, FG = "../../DATA/", "../../FIGURES/"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
C = ["#1f5a96", "#c4532c", "#3d8f4f", "#8a5aa8", "#a08a2a"]
AU = 1.495978707e11

# Fig 1: E320 cycler orbit and turn budget
e = json.load(open(D + "E320_transport.json"))
cy = e["cycler"]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
th = np.linspace(0, 2 * math.pi, 400)
for r, lab, col in ((1.0, "Earth", C[0]), (1.5237, "Mars", C[1])):
    ax[0].plot(r * np.cos(th), r * np.sin(th), lw=0.8, color=col, label=lab)
a, ecc = cy["a_AU"], cy["e"]
r = a * (1 - ecc ** 2) / (1 + ecc * np.cos(th))
ax[0].plot(r * np.cos(th), r * np.sin(th), lw=1.2, color=C[2], label="cycler")
ax[0].set_aspect("equal"); ax[0].legend(frameon=False, fontsize=7); ax[0].set_title("E320: Earth–Mars cycler (AU)", fontsize=9)
vals = [cy["delta_req_deg"], cy["delta_max_deg"]]
ax[1].bar(["δ required", "δ max (200 km)"], vals, color=[C[1], C[0]])
ax[1].set_ylabel("Earth flyby turn (deg)")
ax[1].set_title(f"maintenance {cy["maintenance_dv_kms"]:.2f} km/s per synodic period", fontsize=8)
fig.tight_layout(); fig.savefig(FG + "CP42_E320_cycler.png", dpi=200); plt.close(fig)

# Fig 2: E325 reservoirs, E_rec vs P_acc
e = json.load(open(D + "E325_reservoirs.json"))
fig, ax = plt.subplots(figsize=(7.2, 4.0))
for i, r in enumerate(e["reservoirs"]):
    E, P = r["E_rec_J"], r["P_acc_W"]
    if E != E:
        E = 1e20
    E = abs(E)
    y = max(P, 1e-1)
    col = {"practical-now": C[2], "practical-now (transport)": C[2], "engineering-conceivable": C[4],
           "astrophysical-only": C[3]}.get(r["cls"], "#888888")
    ax.loglog(E, y, "o", color=col)
    ax.annotate(r["reservoir"], (E, y), fontsize=6, xytext=(4, 4 + 9 * (i % 4)), textcoords="offset points", rotation=0)
ax.axhline(1e12, color="k", lw=0.5, ls=":"); ax.text(1e21, 1.5e12, "1 TW", fontsize=7)
ax.set_xlabel("recoverable energy |E_rec| (J)  [NaN placed at 1e20]"); ax.set_ylabel("accessible power P_acc (W)  [0 → 0.1]")
ax.set_title("E325: large reservoirs are not accessible power plants", fontsize=9)
fig.tight_layout(); fig.savefig(FG + "CP42_E325_reservoirs.png", dpi=200); plt.close(fig)

# Fig 3: E326 optics — wave gain and occulter
e = json.load(open(D + "E326_optics.json"))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
b = np.geomspace(0.01, 10, 200)
ax[0].loglog(b, 2 * np.pi * b / (1 - np.exp(-2 * np.pi * b)), color=C[0], label="closed form")
ax[0].loglog([r["beta"] for r in e["wave"]["rows"]], [r["G_limit"] for r in e["wave"]["rows"]], "o", color=C[1], label="Γ-function / quadrature")
ax[0].set_xlabel("β = k r_s"); ax[0].set_ylabel("on-axis gain G"); ax[0].legend(frameon=False, fontsize=7)
s = e["wave"]["sun_1um"]
ax[1].semilogy([x["z_AU"] for x in s], [x["dG_bound"] for x in s], "o-", color=C[0])
ax[1].axhline(1e-3, color="k", lw=0.5, ls=":")
ax[1].set_xlabel("observer distance (AU)"); ax[1].set_ylabel("solar occulter |ΔG/G| bound (1 μm)")
fig.tight_layout(); fig.savefig(FG + "CP42_E326_optics.png", dpi=200); plt.close(fig)

# Fig 4: E319 efficiency vs amplitude (registered scan + post hoc)
e = json.load(open(D + "E319_shell_scaling.json"))
ph = json.load(open(D + "E319_posthoc_small_amplitude.json"))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
rb = e["E319b"]["rows"]
ax[0].semilogx([r["bhat"] for r in rb], [r["Phat"] for r in rb], "o-", color=C[0])
ax[0].set_xlabel("load coupling b̂"); ax[0].set_ylabel("P̂"); ax[0].set_title("E319b: interior optimum", fontsize=8)
pts = [r for r in ph["rows"] if r["amp"] > 1e-6]
ax[1].loglog([r["amp"] for r in rb], [r["eta"] for r in rb], "o", color=C[0], label="E319b (registered)")
ax[1].loglog([r["amp"] for r in pts], [r["eta"] for r in pts], "s", color=C[1], label="post hoc, lower drive")
A = np.geomspace(0.01, 1, 50); ax[1].loglog(A, 0.45 * A, ":", color="k", lw=0.8, label="η = 0.45 A")
ax[1].axvline(0.01, color=C[3], lw=0.6); ax[1].set_xlabel("strain amplitude A"); ax[1].set_ylabel("efficiency η")
ax[1].legend(frameon=False, fontsize=6)
fig.tight_layout(); fig.savefig(FG + "CP42_E319_efficiency.png", dpi=200); plt.close(fig)

# Fig 5: Track B — mechanism controls and neighbourhood (paired Δf vs STATIC, seeds 7000–7015)
if os.path.exists(D + "E331_mechanism_controls.json") and os.path.exists(D + "E322_neighbourhood.json"):
    m = json.load(open(D + "E331_mechanism_controls.json"))
    n = json.load(open(D + "E322_neighbourhood.json"))
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
    items = [("C200_19\n(E329)", m["reference_C200_19"])] + [(k.upper().replace("_", "\n"), v) for k, v in m["rows"].items()]
    ax[0].errorbar(range(len(items)), [v["mean"] for _, v in items], yerr=[2 * v["se"] for _, v in items], fmt="o", color=C[0], capsize=2)
    ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xticks(range(len(items))); ax[0].set_xticklabels([k for k, _ in items], fontsize=6)
    ax[0].set_ylabel("paired Δf vs STATIC (±2 SE)"); ax[0].set_title("E331: friction, not mean stretch", fontsize=8)
    for i, am in enumerate((1.7, 1.9, 2.1)):
        Ps, mu, se = [], [], []
        for P in (150, 200, 250):
            k = f"C{P}_{int(round(am * 10))}"
            v = m["reference_C200_19"] if k == "C200_19" else n["rows"][k]
            Ps.append(P + (i - 1) * 6); mu.append(v["mean"]); se.append(2 * v["se"])
        ax[1].errorbar(Ps, mu, yerr=se, fmt="o-", color=C[i], capsize=2, label=f"a_max = {am}")
    ph = D + "E329_posthoc_P100_P400.json"
    if os.path.exists(ph):
        q = json.load(open(ph))["rows"]
        ax[1].errorbar([100, 400], [q["C100_19"]["mean"], q["C400_19"]["mean"]], yerr=[2 * q["C100_19"]["se"], 2 * q["C400_19"]["se"]],
                       fmt="s", color=C[3], capsize=2, label="P = 100, 400 (post hoc)")
    ax[1].axhline(0, color="k", lw=0.5); ax[1].set_xlabel("period P"); ax[1].legend(frameon=False, fontsize=6)
    ax[1].set_title("E322 neighbourhood", fontsize=8)
    fig.tight_layout(); fig.savefig(FG + "CP42_trackB.png", dpi=200); plt.close(fig)
print("ok")
