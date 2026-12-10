#!/usr/bin/env python3
"""CP41 figures from DATA JSON/NPZ. Output: FIGURES/CP41_*.png"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D, FG = "../../DATA/", "../../FIGURES/"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
C = ["#1f5a96", "#c4532c", "#3d8f4f", "#8a5aa8", "#a08a2a"]

# Fig 1: E310 scaling
e = json.load(open(D + "E310_resonator.json"))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
ds = [r["d"] for r in e["d_scan"]]; Pd = [r["P_load"] for r in e["d_scan"]]; Pc = [r["P_pred_C4"] for r in e["d_scan"]]
ax[0].loglog(ds, Pd, "o", color=C[0], label="simulation"); ax[0].loglog(ds, Pc, "-", color=C[1], label="C4 analytic")
ax[0].set_xlabel("separation d (m)"); ax[0].set_ylabel("load power (W)"); ax[0].set_title(f"E310: slope {e['slope_d']:.3f}"); ax[0].legend(frameon=False)
As = [r["A"] for r in e["A_scan"]]; PA = [r["P_load"] for r in e["A_scan"]]
ax[1].loglog(As, PA, "o", color=C[0]); ax[1].set_xlabel("driver amplitude A (m)"); ax[1].set_title(f"slope {e['slope_A']:.3f}")
fig.tight_layout(); fig.savefig(FG + "CP41_E310_resonator_scaling.png", dpi=200); plt.close(fig)

# Fig 2: E311 traces
z = np.load(D + "E311_traces.npz")
names = [("i_free", "(i) free decay"), ("iv_rotating", "(iv) rotating"), ("ii_tension_pumped", "(ii) tension pumped"),
         ("iii_heat_driven", "(iii) heat driven"), ("v_setpoint", "(v) set-point")]
fig, axs = plt.subplots(5, 1, figsize=(7.2, 6.4), sharex=False)
for a, (k, lab) in zip(axs, names):
    a.plot(z[k + "_t"], z[k + "_R"], lw=0.5, color=C[0]); a.set_ylabel("R"); a.set_title(lab, fontsize=8, loc="left")
axs[-1].set_xlabel("time (model units)")
fig.tight_layout(); fig.savefig(FG + "CP41_E311_shell_arms.png", dpi=200); plt.close(fig)

# Fig 3: E306 load delivery: self-consistent, prescribed, radiation control, dust control (post hoc)
e6 = json.load(open(D + "E306_backreacting_frw.json")); ph = json.load(open(D + "E306_posthoc_dust_control.json"))
fig, ax = plt.subplots(figsize=(7.2, 2.8))
rows = [r for r in e6["rows"] if r["gam"] == 0.1]; prow = [r for r in ph["rows"] if r["gam"] == 0.1]
x = np.arange(len(rows)); w = 0.2
ax.bar(x - 1.5 * w, [r["D_sc"] for r in rows], w, color=C[0], label="oscillating φ, self-consistent")
ax.bar(x - 0.5 * w, [r["D_pres"] for r in rows], w, color=C[1], label="prescribed a(t) (E299-style)")
ax.bar(x + 0.5 * w, [r["D_smooth"] for r in rows], w, color=C[2], label="radiation control (registered)")
ax.bar(x + 1.5 * w, [r["D_dust"] for r in prow], w, color=C[3], label="dust control (post hoc)")
ax.set_xticks(x); ax.set_xticklabels([f"φ₀={r['phi0']}\nH/m={r['H0_over_m']:.2f}" for r in rows])
ax.set_ylabel("comoving load energy D"); ax.set_title("E306 (γ = 0.1): load gets no more with oscillation than without", fontsize=9)
ax.legend(frameon=False, fontsize=7, ncol=2); fig.tight_layout(); fig.savefig(FG + "CP41_E306_load_delivery.png", dpi=200); plt.close(fig)

# Fig 4: atlas — storage / conversion specific energy and classes
e13 = json.load(open(D + "E313_applications.json"))
st = e13["storage_J_per_kg"]
fig, ax = plt.subplots(figsize=(7.2, 3.0))
ks = sorted(st, key=st.get)
ax.barh(range(len(ks)), [np.log10(st[k]) for k in ks], color=[C[0] if ("Kerr" in k or "accretion" in k) else C[4] for k in ks])
ax.set_yticks(range(len(ks))); ax.set_yticklabels([k.split(" (")[0] for k in ks], fontsize=7)
ax.set_xlabel("log10 specific energy (J/kg)"); ax.set_title("E313: gravitational (blue) vs other storage/conversion", fontsize=9)
fig.tight_layout(); fig.savefig(FG + "CP41_E313_specific_energy.png", dpi=200); plt.close(fig)
print("ok")
