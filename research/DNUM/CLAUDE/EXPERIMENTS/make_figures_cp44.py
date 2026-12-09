"""CLAUDE-DNUM CP44 figures. Track A: FIGURES/CP44_system.png. Track B: FIGURES/CP44_phase.png (separate)."""
import json, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda n: json.load(open(os.path.join(ROOT, "DATA", n)))
EX = lambda n: os.path.exists(os.path.join(ROOT, "DATA", n))
F = lambda n: os.path.join(ROOT, "FIGURES", n)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
C = ["#2a6fb0", "#d0632a", "#3a9a5b", "#8a5fb0", "#b0a030"]


def trackA():
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.3))
    ab = D("E347_posthoc_ablation.json"); names = ab["levels"]
    for r in ab["runs"]:
        if r["acc"] != 1.835e-4: continue
        s = r["series"]; ax[0].semilogy(s["t_day"], np.maximum(np.abs(np.array(s["r_over_a"]) - 1), 1e-6), color=C[r["level"]], lw=1, label=names[r["level"]])
    if EX("E347_posthoc_control.json"):
        for r in D("E347_posthoc_control.json")["runs"]:
            if r["acc"] == 1.835e-4 and r["beta"] in (-1.0, 3.0):
                s = r["series"]; ax[0].semilogy(s["t_day"], np.maximum(s["dr"], 1e-6), color="k", lw=1.2, ls="--" if r["beta"] < 0 else ":",
                                                 label=f"full + current I∝r^{3 + r['beta']:.0f} (β={r['beta']:+.0f}, post hoc)")
    ax[0].set_xlabel("time [day]"); ax[0].set_ylabel("|r/a_Io − 1|"); ax[0].set_title("10 kW/t equilibrium: what destabilises it", fontsize=9)
    ax[0].set_ylim(1e-6, 30); ax[0].legend(fontsize=6, frameon=False, loc="upper left", ncol=2)
    e = D("E348_bare_tether_oml.json")["best"]
    for i, d in enumerate((0.5, 1.0, 2.0)):
        Ls = [5, 10, 20, 50]; ax[1].plot(Ls, [e[f"{L}km_x{d}"]["P_per_kg"] for L in Ls], "o-", color=C[i], label=f"Io torus density ×{d}")
    ax[1].axhline(2.0, color="0.5", ls=":", lw=0.9); ax[1].text(5.2, 2.15, "solar array at Jupiter (≈2 W/kg, recalled)", fontsize=6.5, color="0.4")
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xticks([5, 10, 20, 50]); ax[1].set_xticklabels(["5", "10", "20", "50"]); ax[1].minorticks_off(); ax[1].set_xlabel("tether length [km]"); ax[1].set_ylabel("load power / tether mass [W/kg]")
    ax[1].legend(fontsize=7, frameon=False); ax[1].set_title("Self-consistent bare tape (OML), at Io", fontsize=9)
    m = D("E349_moon_comparison.json")["rows"]; mo = list(m)
    x = np.arange(len(mo)); w = 0.25
    for i, d in enumerate((0.5, 1.0, 2.0)): ax[2].bar(x + (i - 1) * w, [max(m[k][f"usable_x{d}"], 1e-6) for k in mo], w, color=C[i], label=f"×{d}")
    ax[2].set_yscale("log"); ax[2].set_xticks(x); ax[2].set_xticklabels([f"{k}\n(1−n/Ω={m[k]['env']['frac']:.2f})" for k in mo], fontsize=7)
    ax[2].set_ylabel("usable specific power [W/kg]"); ax[2].set_title("Which moon? density beats efficiency", fontsize=9); ax[2].legend(fontsize=7, frameon=False, title="density", title_fontsize=7)
    fig.tight_layout(); fig.savefig(F("CP44_system.png"), dpi=144); plt.close(fig)


def trackB():
    d = D("E351_phase_scan.json"); r = d["rows"]
    ph = {"PH000": 0, "PH045": 45, "PH090": 90, "PH180": 180, "PH225": 225, "PH270": 270}
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
    xs = list(ph.values()); ys = [r[a]["df_paired"]["mean"] for a in ph]; es = [2 * r[a]["df_paired"]["se"] for a in ph]
    ax[0].errorbar(xs, ys, yerr=es, fmt="o", color="k", capsize=3, label="full amplitude")
    c = d["harmonic_fit"]["coef"]; f = np.linspace(0, 2 * np.pi, 200)
    ax[0].plot(np.degrees(f), c["C"] + c["A"] * np.cos(f) + c["B"] * np.sin(f) + c["C2"] * np.cos(2 * f) + c["D2"] * np.sin(2 * f), color=C[0], lw=1, label="2-harmonic fit")
    for a, phv, col in (("AMP50_000", 0, C[1]), ("AMP50_180", 180, C[1])):
        ax[0].errorbar(phv + 6, r[a]["df_paired"]["mean"], yerr=2 * r[a]["df_paired"]["se"], fmt="s", color=col, capsize=3, label="half amplitude" if phv == 0 else None)
    ax[0].axhline(0, color="0.6", lw=0.7); ax[0].axhline(d["C4"]["mean"], color=C[2], lw=0.8, ls="--", label="rectified part C₄")
    ax[0].set_xticks([0, 90, 180, 270, 360]); ax[0].set_xlabel("modulation phase φ [deg]"); ax[0].set_ylabel("Δf vs STATIC (±2 SE)")
    ax[0].legend(fontsize=7, frameon=False); ax[0].set_title("Phase dependence of the friction effect", fontsize=9)
    arms = ["PH000", "CONST_M", "CONST_P"]; lab = ["modulated\n(W_H +725)", "constant γ<0\n(matched W_H)", "constant γ>0"]
    ax[1].bar(range(3), [r[a]["df_paired"]["mean"] for a in arms], yerr=[2 * r[a]["df_paired"]["se"] for a in arms], color=[C[1], C[2], C[3]], capsize=3)
    for i, a in enumerate(arms): ax[1].text(i, -0.095, f"W_H = {r[a]['W_H']['mean']:+.0f}", ha="center", fontsize=7)
    ax[1].set_ylim(-0.1, 0.035)
    ax[1].axhline(0, color="0.5", lw=0.7); ax[1].set_xticks(range(3)); ax[1].set_xticklabels(lab, fontsize=7.5); ax[1].set_ylabel("Δf vs STATIC")
    ax[1].set_title("Same net work, different timing", fontsize=9)
    fig.tight_layout(); fig.savefig(F("CP44_phase.png"), dpi=144); plt.close(fig)


if __name__ == "__main__":
    trackA()
    if EX("E351_phase_scan.json"): trackB()
