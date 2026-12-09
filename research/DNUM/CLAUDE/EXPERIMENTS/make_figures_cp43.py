"""CLAUDE-DNUM CP43 figures. Track A: FIGURES/CP43_tether.png. Track B: FIGURES/CP43_trackB.png (separate figure)."""
import json, os, math, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda n: json.load(open(os.path.join(ROOT, "DATA", n)))
F = lambda n: os.path.join(ROOT, "FIGURES", n)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
C1, C2, C3, C4 = "#2a6fb0", "#d0632a", "#3a9a5b", "#8a5fb0"


def trackA():
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
    reg = D("E342_tether_jacobi.json")["E342c_detail"]["hist"]; ph = D("E342_posthoc_two_sided.json")["hist"]
    rs = 2.238147319009467
    for h, c, lab in ((reg, C1, "registered controller (E342c)"), (ph, C2, "two-sided controller (post hoc)")):
        ax[0].plot([x["t_day"] for x in h], [x["q_RJ"] for x in h], color=c, label=lab)
        ax[0].plot([x["t_day"] for x in h], [x["a_RJ"] for x in h], color=c, ls="--", lw=0.9)
    ax[0].axhline(rs, color="0.5", lw=0.8, ls=":"); ax[0].text(2, rs + 0.05, "synchronous radius", fontsize=7, color="0.4")
    ax[0].set_xlabel("time [day]"); ax[0].set_ylabel("periapsis q (solid), a (dashed) [R_J]"); ax[0].legend(fontsize=7, frameon=False, loc="center right")
    ax[0].set_title("No sink: generation stops at q = r_s", fontsize=9)
    E = D("E343_io_sink.json")["runs"]
    cols = {"Io_impact": C2, "out": C1, "in": C4, "time": C3}
    for r in E:
        ax[1].scatter(r["t_exit_day"], r["Eel_J_per_kg"] * 1000 / 3.6e9, color=cols[r["reason"]], s=14)
    for k, c in cols.items(): ax[1].scatter([], [], color=c, s=14, label={"Io_impact": "hit Io", "out": "left band (out)", "in": "left band (in)", "time": "trapped 5 yr"}[k])
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("time in band [day]"); ax[1].set_ylabel("energy generated [MWh per tonne]")
    ax[1].legend(fontsize=7, frameon=False); ax[1].set_title("E343: 32 craft near Io, 10 A tether", fontsize=9)
    S = D("E343_posthoc_thrust_scan.json")["scan"]
    acc = [s["acc"] for s in S]
    ax[2].plot(acc, [s["theta_star_deg"] for s in S], color="0.3", lw=1, label="equilibrium lead angle θ*")
    for s in S:
        ok = s["survived_2yr"]; ax[2].vlines(s["acc"], max(s["lam_min_deg"], 0), min(s["lam_max_deg"], 60), color=C3 if ok else C2, lw=3)
    ax[2].vlines([], 0, 0, color=C3, lw=3, label="libration range, stable 2 yr"); ax[2].vlines([], 0, 0, color=C2, lw=3, label="unstable")
    ax[2].set_xscale("log"); ax[2].set_ylim(0, 60); ax[2].set_xlabel("tether thrust / mass [m s⁻²]"); ax[2].set_ylabel("lead angle ahead of Io [deg]")
    sec = ax[2].secondary_xaxis("top", functions=(lambda a: a * 56830.0, lambda p: p / 56830.0)); sec.set_xlabel("ideal electrical power [kW per tonne]", fontsize=8)
    ax[2].legend(fontsize=7, frameon=False, loc="upper right"); ax[2].set_title("Co-orbital equilibrium (post hoc)", fontsize=9, pad=24)
    fig.tight_layout(); fig.savefig(F("CP43_tether.png"), dpi=144); plt.close(fig)


def trackB():
    e = D("E344_friction_work.json"); f = D("E345_timing_control.json") if os.path.exists(os.path.join(ROOT, "DATA", "E345_timing_control.json")) else None
    arms = ["C200_19", "CONST_A", "FRICTION_ONLY", "INVERTED"]; rows = dict(e["rows"])
    if f: rows.update(f["rows"]); arms += ["FRIC_CONST", "FRIC_NEG"]
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    x = np.arange(len(arms)); m = [rows[a]["df_paired"]["mean"] for a in arms]; s = [2 * rows[a]["df_paired"]["se"] for a in arms]
    ax[0].bar(x, m, yerr=s, color=[C1, "0.6", C2, C4, C3, "#b0a030"][:len(arms)], capsize=3)
    ax[0].axhline(0, color="0.3", lw=0.8); ax[0].set_xticks(x); ax[0].set_xticklabels([a.replace("_", "\n") for a in arms], fontsize=7)
    ax[0].set_ylabel("Δf vs STATIC (±2 SE)"); ax[0].set_title("Effect on vacuum conversion", fontsize=9)
    wh = [rows[a]["W_H"]["mean"] for a in arms]; ws = [2 * rows[a]["W_H"]["se"] for a in arms]
    ax[1].errorbar(wh, m, xerr=ws, yerr=s, fmt="o", color="0.2", ecolor="0.6", capsize=2)
    for a, xx, yy in zip(arms, wh, m): ax[1].annotate(a, (xx, yy), fontsize=6.5, xytext=(4, 3), textcoords="offset points")
    ax[1].axhline(0, color="0.6", lw=0.6); ax[1].axvline(0, color="0.6", lw=0.6)
    ax[1].set_xlabel("net friction work W_H = −∫H Σwφ̇² dt"); ax[1].set_ylabel("Δf vs STATIC"); ax[1].set_title("Does net energy removal explain Δf?", fontsize=9)
    fig.tight_layout(); fig.savefig(F("CP43_trackB.png"), dpi=144); plt.close(fig)


if __name__ == "__main__":
    trackA()
    if os.path.exists(os.path.join(ROOT, "DATA", "E344_friction_work.json")): trackB()
