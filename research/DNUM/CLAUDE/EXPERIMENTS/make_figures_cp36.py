"""CLAUDE-DNUM CP36 figures: FIGURES/CLAUDE-DNUM-CP36_overview.png (field-theory selection, 3D R_c, junction) and
FIGURES/CLAUDE-DNUM-CP36_qgc.png (ring formula, half filling, finite coupling, QGC11 reconstruction)."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); D = lambda f: json.load(open(os.path.join(R, "DATA", f)))
C = dict(rich="#1f77b4", sink="#d62728", damp="#7f7f7f", rek="#2ca02c", a="#9467bd", b="#ff7f0e", c="#17becf")

e232 = D("E232_radiation_only_removal.json")["summary"]; e247 = D("E247_rekink_ensemble.json"); e246 = D("E246_wobble_recoil.json")
e248 = D("E248_critical_radius_3d.json"); e249 = D("E249_israel_junction_backreaction.json")
fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
a = ax[0, 0]
for k, lab, c in (("RICH", "radiation retained (E232)", C["rich"]), ("SINK", "bulk radiation removed (E232)", C["sink"]), ("DAMP", "whole field damped (E232)", C["damp"])):
    t = [z[0] for z in e232[k]["traj"]]; f = [z[1] for z in e232[k]["traj"]]; a.plot(t, f, c=c, label=lab)
t = [z[0] for z in e247["summary"]["traj"]]; f = [z[1] for z in e247["summary"]["traj"]]
a.plot(t, f, c=C["rek"], lw=2.5, label="REKINK: wall excitations also removed (E247)")
a.axhline(0.5, c="k", lw=0.5, ls=":"); a.axvline(30, c="k", lw=0.5, ls="--")
a.set_xlabel("t − t_f'"); a.set_ylabel("light-vacuum fraction f_L"); a.set_title("E247: selection needs wall-localised excitations"); a.legend(fontsize=7.5)
a = ax[0, 1]
for r in e246["runs"]:
    if r["variant"] != "OPEN": continue
    tr = np.array(r["traj"]); sgn = 1 if r["eta"] > 0 else -1
    a.plot(tr[:, 0], sgn * (tr[:, 1] - tr[0, 1]), c={0.5: C["a"], 1.0: C["b"], 2.0: C["c"]}[r["A"]], ls="-" if r["eta"] > 0 else "--",
           label=f"A = {r['A']:g}, η = {r['eta']:+.1f}")
a.axhline(0, c="k", lw=0.5); a.set_xlabel("t"); a.set_ylabel("wall displacement toward heavy vacuum")
a.set_title("E246: wobbling wall recoils toward the heavy side\n(open box; momentum balance ≈ 1 %)"); a.legend(fontsize=7, ncol=2)
a = ax[0, 2]
rows = e248["E248a"]
for d, mk in ((2, "o"), (3, "s")):
    rr = [r for r in rows if r["d"] == d]
    a.plot([r["dV"] for r in rr], [r["R_num"] for r in rr], mk, ms=9, label=f"d = {d}: static saddle (shooting)")
dv = np.linspace(0.5, 1.1, 50); sig = rows[0]["sigma"]
a.plot(dv, sig / dv, c="k", lw=0.8, label="σ/ΔV (2D)"); a.plot(dv, 2 * sig / dv, c="k", lw=0.8, ls="--", label="2σ/ΔV (3D)")
a.set_xlabel("ΔV"); a.set_ylabel("critical radius"); a.set_title("E248a: R_c = (d − 1)σ/ΔV  (3D carries a factor 2)"); a.legend(fontsize=8)
a = ax[1, 0]
if "balls" in e248.get("E248b", {}):
    for b in e248["E248b"]["balls"]:
        v = np.array(b["vol"]); a.plot(v[:, 0], v[:, 1], marker=".", label=f"3D lattice ball R0 = {b['Rf']:g} R_num")
    a.set_yscale("log"); a.set_xlabel("t (overdamped flow)"); a.set_ylabel("light volume"); a.set_title("E248b: 96³ lattice, R_num = %.2f" % e248["E248b"]["bubble"]["R_num"]); a.legend(fontsize=8)
a = ax[1, 1]
tab = e249["table"]; g = np.array([r["g"] for r in tab]); Rr = np.array([r["R_over_Rflat"] for r in tab])
a.semilogx(g, Rr, "o", ms=4, label="junction static solution"); a.semilogx(g, 1 / (1 + 0.75 * g), c="k", lw=0.8, label="2σ/(ε + 6πGσ²)")
a.set_xlabel("g = 8πGσ²/ε"); a.set_ylabel("R_* / (2σ/ε)"); a.set_title("E249: gravity shrinks the critical domain\n(Minkowski in / SdS out; constraint kept to 2e-12)"); a.legend(fontsize=8)
a = ax[1, 2]; a.axis("off")
txt = ("CP36 KISS (field-theory side)\n\n"
       "• Residual 1D selection after bulk-radiation removal\n  vanishes when wall excitations are erased (E247):\n  f_L 0.471 → 0.452 (SINK: 0.471 → 0.771).\n"
       "• Wobbling walls radiate more momentum into the\n  light side → recoil toward heavy → light grows (E246).\n"
       "• 3D critical size: R_c = 2σ/ΔP, not σ/ΔP (E248).\n"
       "• Self-gravity: R_* = 2σ/(ε + 6πGσ²) (E249);\n  1 % shift at g ≈ 0.013.\n"
       "• No cosmogenesis mechanism established (H36-6).")
a.text(0, 1, txt, va="top", fontsize=10, family="monospace")
fig.tight_layout(); fig.savefig(os.path.join(R, "FIGURES", "CLAUDE-DNUM-CP36_overview.png"), dpi=130)

# ---------------- QGC / matter-geometry figure
e243 = D("E243_244_ring_theorem_qgc11_audit.json"); e245 = D("E245_finite_coupling_half_filling.json")
fig, ax = plt.subplots(2, 2, figsize=(12, 8.6))
a = ax[0, 0]; N = np.arange(6, 101)
a.loglog(N, 4 * (1 - np.cos(np.pi / N)), c=C["a"], label="fixed m = 2: ΔE = 4(1 − cos π/N)")
a.loglog(N[N % 2 == 0], N[N % 2 == 0] / math.sqrt(2) - 2 / np.sin(np.pi / N[N % 2 == 0]), c=C["sink"], label="half filling: N/√2 − 2/sin(π/N)")
a.set_xlabel("N"); a.set_ylabel("fragmentation energy advantage (t = 1)"); a.set_title("E243: number vs density"); a.legend(fontsize=8)
a = ax[0, 1]
h = e243["E243bc"]["half"]; Nh = np.array([r["N"] for r in h]); a.plot(Nh, [r["best"] / r["N"] for r in h], "o", ms=3, c=C["sink"], label="bosons: optimum (DP)")
a.plot(Nh, [r["conn"] / r["N"] for r in h], c=C["rich"], label="bosons: connected C_N")
fh = e243["E243bc"]["fermion_half"]; a.plot([r["N"] for r in fh], [r["best"] / r["N"] for r in fh], "s", ms=3, c=C["rek"], label="fermions: optimum (C3¹, C6³)")
a.axhline(-1 / math.sqrt(2), c="k", ls="--", lw=0.8, label="bound −1/√2 (all-squares, any m)"); a.axhline(-2 / math.pi, c="k", ls=":", lw=0.8)
a.set_xlabel("N"); a.set_ylabel("ground energy per vertex, m = N/2"); a.set_title("E243c–e: half filling"); a.legend(fontsize=7.5)
a = ax[1, 0]
for Nk, c in (("8", C["a"]), ("12", C["b"]), ("16", C["c"])):
    s = e245["scan"][Nk]; a.semilogx([r["t"] for r in s], [r["P_squares"] for r in s], "-o", c=c, ms=4, label=f"N = {Nk}: P(all squares)")
    a.semilogx([r["t"] for r in s], [r["P_connected"] for r in s], "--", c=c, lw=0.8)
    a.axvline(e245["tstar"][Nk], c=c, lw=0.5)
a.set_xlabel("t/K (matter hopping / geometric switching)"); a.set_ylabel("ground-state weight"); a.set_title("E245: finite coupling — t*/K grows with N\n(dashed: connected C_N)"); a.legend(fontsize=8)
a = ax[1, 1]
p = e243["E244"]["predictions"]; tg = e243["E244"]["targets"]; ks = ["m1_biased", "m2_biased", "m3_biased", "m1_unbiased", "m2_unbiased", "m3_unbiased"]
x = np.arange(len(ks)); a.bar(x - 0.2, [tg[k] for k in ks], 0.4, label="PRS23 (principal)"); a.bar(x + 0.2, [p[k] for k in ks], 0.4, label="reconstruction")
a.set_xticks(x); a.set_xticklabels([k.replace("_", "\n") for k in ks], fontsize=8); a.set_ylabel("P(fragmented)")
a.set_title("E244: QGC11 component reward reconstructed\nβ = %.2f, ε_c = %.3f (N = 6, labeled 60:10)" % (e243["E244"]["beta"], e243["E244"]["eps_component"])); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(R, "FIGURES", "CLAUDE-DNUM-CP36_qgc.png"), dpi=130)
print("ok")
