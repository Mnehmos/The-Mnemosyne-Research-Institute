"""Figure for CLAUDE-DNUM CP04: FIGURES/CLAUDE-DNUM-CP04_overview.png (data from DATA/E17-E21)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e17, e18, e20, e21 = D("E17_kerr_orbit_sweep.json"), D("E18_compton_degeneracy.json"), D("E20_robust_control.json"), D("E21_comparative_advantage.json")
C1, C2, C3, C4, GR = "#0b7285", "#6741d9", "#c05621", "#2b8a3e", "#868e96"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 3, figsize=(11, 7.0))

a = ax[0, 0]; R = e17["rows"]; r = [d["r"] for d in R]
a.plot(r, [d["Pi_captured"] for d in R], "o-", color=C1, ms=3, label="captured projected solid angle (sr)")
a.plot(r, [d["Pi_negE"] for d in R], "s-", color=C3, ms=3, label="of which E ≤ 0 (sr)")
a.plot(r, [d["E_captured"] for d in R], "^-", color=C2, ms=3, label="captured Killing energy (σT⁴/π)")
a.axvline(2.0, color=GR, lw=0.6, ls=":"); a.text(2.05, 2.9, "ergosphere edge", fontsize=6.5, color=GR)
a.set_xlabel("orbit radius r / r_g (a* = 0.998, prograde)"); a.legend(fontsize=6.3, frameon=False, loc="center right")
a.set_title("(a) Orbiting radiator vs radius", fontsize=9, loc="left")

b = ax[0, 1]; B = e17["budget"]
n = np.geomspace(1e-3, 1e8, 100); mp, c = 1.67262192e-27, 299792458.0
for vr, ls in [(0.1, "-"), (0.01, "--")]:
    b.loglog(n, n * 1e6 * mp * (vr * c) ** 2, ls, color=C3, label=f"plasma drag, v_rel = {vr}c")
b.axhline(B["P_rad_scale_Pa"], color=C1, label="300 K radiation recoil scale σT⁴/c")
b.axvspan(1e6, 1e8, color="#f3e3e3", zorder=0); b.text(1.5e6, 1e-9, "RIAF near\nSgr A*", fontsize=6.5, color=C3)
b.set_xlabel("ambient density (cm⁻³)"); b.set_ylabel("pressure (Pa)"); b.legend(fontsize=6.5, frameon=False, loc="upper left")
b.set_title("(b) Can recoil beat drag?", fontsize=9, loc="left")

cax = ax[0, 2]; F = e18["F_gamma"]; gs = sorted(F, key=float)
for th, col in zip(["0.25", "1.0", "4.0", "8.43"], [GR, C1, C2, C3]):
    cax.loglog([float(g) for g in gs], [F[g][th] for g in gs], "o-", ms=3, color=col, label=f"Θₑ = {th}")
g = np.geomspace(1.2, 9, 40); cax.loglog(g, 1 / (4 * g ** 2) * 4 / 4, "k:", lw=1, label="γ⁻²/4 (shape only)")
cax.set_xlabel("inflow Lorentz factor γ"); cax.set_ylabel("X_out(γ) / X_out(1)")
cax.set_title("(c) Suppression depends on Θₑ", fontsize=9, loc="left"); cax.legend(fontsize=6.3, frameon=False)

d = ax[1, 0]; P = e18["degeneracy_pairs"]
for i, (k, v) in enumerate(P.items()):
    for j, (lab, s, col) in enumerate([("moving", v["moving"], C3), ("static", v["static"], C1)]):
        y = i + (0.15 if j == 0 else -0.15)
        d.plot([s["q10"], s["q90"]], [y, y], color=col, lw=2.2)
        d.plot(s["q50"], y, "o", color=col, ms=4)
d.set_yticks(range(len(P))); d.set_yticklabels([k.replace("moving ", "").replace(", ", "\n") + f"\nvs static Θ={v['static_theta_equiv']:.2f}" for k, v in P.items()], fontsize=6.3)
d.set_xlabel("log₁₀ escaping gain: 10–50–90% (energy-weighted)")
d.plot([], [], color=C3, lw=2, label="moving hot gas"); d.plot([], [], color=C1, lw=2, label="static gas, same mean")
d.legend(fontsize=6.5, frameon=False, loc="lower right"); d.set_title("(d) Equal-mean pairs: shape differs only at high γ", fontsize=9, loc="left")

e = ax[1, 1]; RS = e20["results"]
sc = ["nominal", "noise1K", "bias1K+noise1K", "eps_fault-10%", "compound", "compound+pump2%"]
for j, (ctl, col) in enumerate([("shed", GR), ("neon", C2), ("mpc", C4)]):
    e.bar(np.arange(len(sc)) + (j - 1) * 0.27, [RS[f"{s}|{ctl}"]["peak_max"] - 380 for s in sc], 0.26, bottom=380, color=col,
          label={"shed": "fixed 58% shed", "neon": "NEON law (2 K margin)", "mpc": "MPC (2 K margin)"}[ctl])
e.axhline(390, color="k", lw=0.7); e.set_ylim(380, 396)
e.set_xticks(range(len(sc))); e.set_xticklabels(sc, fontsize=6, rotation=30, ha="right"); e.set_ylabel("worst peak Te (K)")
e.set_title("(e) Controllers under compound faults", fontsize=9, loc="left"); e.legend(fontsize=6.3, frameon=False, loc="upper left")

f = ax[1, 2]; mg = np.geomspace(1e-5, 1e3, 100)
for Sr, col in [(0.1, C1), (1.0, C2), (10.0, C3)]:
    f.loglog(mg, (3 * Sr / (0.9 * mg * 5.670374419e-8)) ** 0.25, color=col, label=f"radiator {Sr} kg/m²")
f.axhline(300, color=GR, lw=0.6, ls=":"); f.axhspan(3, 30, color="#e7f5ff", zorder=0); f.text(2e-5, 12, "N3 cryo-compute band (3–30 K)", fontsize=6.5, color=C1)
f.set_xlabel("power-system specific mass m_g (kg/W)"); f.set_ylabel("mass-optimal compute temperature (K)")
f.set_title("(f) When is cold computing worth it?", fontsize=9, loc="left"); f.legend(fontsize=6.5, frameon=False)
fig.tight_layout()
out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP04_overview.png"); fig.savefig(out, dpi=180); print("wrote", out)
