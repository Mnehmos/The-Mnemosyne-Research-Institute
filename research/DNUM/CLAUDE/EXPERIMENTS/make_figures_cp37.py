"""CLAUDE-DNUM CP37 figures: FIGURES/CLAUDE-DNUM-CP37_geometry.png (E251–E255) and FIGURES/CLAUDE-DNUM-CP37_walls.png (E256–E259)."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); D = lambda f: json.load(open(os.path.join(R, "DATA", f)))
C = dict(A="#1f77b4", B="#d62728", C="#2ca02c", D="#9467bd", E="#ff7f0e", F="#7f7f7f", G="#17becf")

g = D("E251_254_normalized_geometry.json"); dyn = D("E255_persistence_dynamics.json")
fig, ax = plt.subplots(2, 2, figsize=(12, 8.6))
a = ax[0, 0]
w = g["E251"]["16"]["size_weighted"]; ks = sorted(int(k) for k in w)
a.bar(ks, [w[str(k)] for k in ks], color=C["A"])
a.set_xlabel("component size l (N = 16)"); a.set_ylabel("fraction of vertices in components of size l")
a.set_title("E251: t/K = 100, P_sq = %.4f but P_conn = %.3f\n⇒ square suppression ≠ connectivity" % (g["E251"]["16"]["P_squares"], g["E251"]["16"]["P_connected"]))
a = ax[0, 1]
Ns = np.array([8, 12, 16]); NN = np.linspace(7, 22, 100)
for var, col in (("B", C["B"]), ("C", C["C"])):
    ts = g["tstar_" + var]; xs = sorted(int(k) for k in ts); a.plot(xs, [ts[str(k)] for k in xs], "o", c=col, ms=8, label="t*_%s (normalised %s)" % (var, "adjacency" if var == "B" else "Laplacian"))
    fits = g["E254_fits_frozen"]
    for mk, ls in (("M1", "-"), ("M2", "--"), ("M3", ":")):
        p = fits[f"{var}_{mk}"]["params"]
        y = {"M1": p[0] + p[1] / NN, "M2": p[0] + p[1] * np.log(NN), "M3": p[0] * NN**p[1]}[mk]
        a.plot(NN, y, c=col, ls=ls, lw=0.9, label=f"{var} {mk} (frozen on N ≤ 16)" if var == "B" else None)
a.axvline(18, c="k", lw=0.5, ls=":"); a.set_xlabel("N (half filling)"); a.set_ylabel("t*/K0 (P_squares = 1/2)")
a.set_title("E252/E254: t*_B = t*_A/N; N = 20 held out"); a.legend(fontsize=7)
a = ax[1, 0]
fm = g["fixed_m2"]
for var, col in (("B", C["B"]), ("C", C["C"])):
    r = [x for x in fm if x["variant"] == var]; a.plot([x["N"] for x in r], [x["P_connected"] for x in r], "o-", c=col, label=f"P_connected, variant {var}")
    a.plot([x["N"] for x in r], [x["E_largest_frac"] for x in r], "s--", c=col, alpha=0.6, label=f"⟨largest component⟩/N, {var}")
a.axhline(0.5, c="k", lw=0.5, ls=":"); a.set_xlabel("N (fixed m = 2)"); a.set_ylabel("ground-state weight / fraction"); a.set_ylim(0, 1)
a.set_title("E254b: fixed m = 2, t/K0 = 10"); a.legend(fontsize=7)
a = ax[1, 1]
r16 = dyn["results"]["16"]["runs"][1]; tt = np.arange(0, 200.0001, 0.5)[::40]
for name, col in (("SQ", C["B"]), ("CONN", C["A"]), ("SQg", C["E"]), ("CONNg", C["G"])):
    s = r16["starts"][name]; k = s["class_"]; a.plot(tt, s["trace_sample"][k], "o-", c=col, ms=3, label=f"start {name}: weight in {k}")
    a.axhline(s["diag"][k], c=col, lw=0.8, ls=":")
a.axhline(r16["ground"]["P_SQ"], c="k", lw=0.8, ls="--", label="ground-state P_SQ")
a.set_xlabel("time (units 1/K0)"); a.set_ylabel("initial-class weight"); a.set_title("E255: N = 16, t = t*_B (dotted: diagonal ensemble)"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(R, "FIGURES", "CLAUDE-DNUM-CP37_geometry.png"), dpi=130); plt.close(fig)

w = D("E256_wall_mode_isolation.json"); r = D("E257_recoil_reversal.json"); j = D("E259_260_junction_global_thermal.json"); d2 = D("E258_2d_disc_recoil.json")
fig, ax = plt.subplots(2, 2, figsize=(12, 8.6))
a = ax[0, 0]; S = w["summary"]
labs = [("A_E232", "A: none removed"), ("B_E232", "B: bulk sink"), ("F", "F: sham"), ("D", "D: −shape mode"), ("C", "C: −continuum"), ("E", "E: −both"), ("D0", "D0: −shape, no sink")]
vals = [S[k]["delta"] for k, _ in labs]
a.bar(range(len(labs)), [x[0] for x in vals], yerr=[x[1] for x in vals], color=[C["A"], C["B"], C["F"], C["D"], C["C"], C["E"], C["G"]], capsize=3)
a.set_xticks(range(len(labs))); a.set_xticklabels([l for _, l in labs], rotation=30, ha="right", fontsize=8)
a.axhline(0.10, c="k", lw=0.5, ls=":"); a.axhline(0.20, c="k", lw=0.5, ls="--")
a.set_ylabel("Δf_L = f_L(400) − f_L(30)"); a.set_title("E256: shape mode neither necessary nor sufficient")
a = ax[0, 1]
for side, mk in (("heavy", "o"), ("light", "s")):
    for eta, col in ((0.1, C["A"]), (0.3, C["B"]), (0.6, C["C"])):
        P = [p for p in r["packets"] if p["side"] == side and p["eta"] == eta]
        a.plot([p["omega"] for p in P], [-p["P_toward_light"] for p in P], mk + "-", c=col, label=f"η = {eta}, from {side} side")
        a.plot([p["omega"] for p in P], [p["E_in"] / p["omega"] * p["linear_prediction_toward_heavy"] for p in P], mk, mfc="none", c=col, ms=10)
a.axhline(0, c="k", lw=0.6); a.set_xlabel("packet frequency ω"); a.set_ylabel("wall momentum toward HEAVY")
a.set_title("E257: all packets push toward heavy (open: linear prediction)"); a.legend(fontsize=6.5, ncol=2)
a = ax[1, 0]
T = j["table"]; gg = np.array([x["g"] for x in T]); a.semilogx(gg, [x["beta_out"] for x in T], c=C["B"], label="β_out (signed)")
a.semilogx(gg, [x["R"] for x in T], c=C["A"], label="R_*/R_flat"); a.axvline(4, c="k", ls="--", lw=0.8); a.axhline(0, c="k", lw=0.5)
a.text(4.3, 0.6, "g = 4: β_out = 0\nNariai (27m²χ = 1)", fontsize=8); a.set_xlabel("g = 8πGσ²/ε"); a.set_title("E259: junction across g = 4"); a.legend(fontsize=8)
a = ax[1, 1]
for rr in d2["runs"]:
    rec = np.array(rr["rec"]); a.plot(rec[:, 0], rec[:, 2], c=C["A"] if rr["kind"] == "light" else C["B"], ls="-" if rr["A"] == 0 else "--",
                                      label=f"{rr['kind']} disc, A = {rr['A']}  (t_c = {rr['t_c']:.2f})")
tt = np.linspace(0, 25 * math.pi / 2, 100); a.plot(tt, 25 * np.cos(tt / 25), c="k", lw=0.6, ls=":", label="Nambu–Goto R0 cos(t/R0)")
a.set_xlabel("t"); a.set_ylabel("equivalent radius √(area/π)"); a.set_title("E258: 2D discs (registered criterion failed)"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(R, "FIGURES", "CLAUDE-DNUM-CP37_walls.png"), dpi=130); plt.close(fig)
print("ok")
