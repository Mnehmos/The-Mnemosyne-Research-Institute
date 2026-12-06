"""Figure for CLAUDE-DNUM CP05: FIGURES/CLAUDE-DNUM-CP05_overview.png (data from DATA/E22-E25)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e22, e23, e24, e25 = D("E22_kerr_kinematic_families.json"), D("E23_tail_on_polarization.json"), D("E24_h17_h21_bounds.json"), D("E25_benchtop_v2.json")
C1, C2, C3, C4, GR = "#0b7285", "#6741d9", "#c05621", "#2b8a3e", "#868e96"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 3, figsize=(11, 7.0))

a = ax[0, 0]
for key, lab, col, mk in [("K1", "K1 prograde circular", C1, "o"), ("K2_retro", "K2 retrograde circular", C3, "s"), ("K3_ZAMO", "ZAMO (K3 at γ = 1)", C2, "^")]:
    R = e22[key]; a.semilogx([d["r"] for d in R], [d["g_max_captured"] for d in R], mk + "-", color=col, ms=3, label=lab)
a.axhline(1, color="k", lw=0.7); a.text(1.15, 1.012, "g = 1 (no Doppler gain)", fontsize=6.5)
R = e22["K1"]; a.semilogx([d["r"] for d in R if d["g_max_classII"]], [d["g_max_classII"] for d in R if d["g_max_classII"]], "o:", color=C1, ms=2.5, label="K1, Class II only")
a.set_xlabel("orbit / emitter radius r / r_g (a* = 0.998)"); a.set_ylabel("max g over captured rays")
a.set_title("(a) Conjecture K1 holds; retrograde orbits exceed g = 1", fontsize=9, loc="left"); a.legend(fontsize=6.3, frameon=False, loc="lower right")

b = ax[0, 1]; R = e22["K1"]; r = np.array([d["r"] for d in R])
b.semilogx(r, [d["plate_E_captured_per_proper_time"] for d in R], "o-", color=GR, ms=3, label="per proper second (E17 / NEON convention)")
b.semilogx(r, [d["plate_E_captured_per_distant_time"] for d in R], "o-", color=C1, ms=3, label="per distant second (NEON's OQ-03 rule)")
R2 = e22["K2_retro"]; b.semilogx([d["r"] for d in R2], [d["plate_E_captured_per_distant_time"] for d in R2], "s-", color=C3, ms=3, label="K2 retrograde, per distant second")
k = int(np.argmax([d["plate_E_captured_per_distant_time"] for d in R])); b.plot(r[k], R[k]["plate_E_captured_per_distant_time"], "*", color="k", ms=8, label=f"distant-clock peak, r = {r[k]:g}")
b.set_xlabel("orbit radius r / r_g"); b.set_ylabel("captured Killing power per unit area (σT⁴/π)")
b.set_title("(b) Clock choice moves the optimum outward", fontsize=9, loc="left"); b.legend(fontsize=6.3, frameon=False, loc="upper right")

c = ax[0, 2]; S = e22["spin_classI"]; sp = sorted(S, key=float)
c.plot([float(s) for s in sp], [S[s]["classI_power_ceiling_pi"] for s in sp], "o-", color=C1, ms=3, label="power ceiling (units π σT⁴r_g²)")
c.plot([float(s) for s in sp], [S[s]["classI_entropy_ceiling_pi"] for s in sp], "s-", color=C2, ms=3, label="entropy ceiling (units π σT³r_g²)")
c.set_xlabel("spin a*"); c.set_ylabel("Class I ceiling, g ≤ 1 emitters")
env = e22["K3_envelope"]
c.text(0.02, 92.5, "K3 (|γ_ZAMO| ≤ γ_max): ×[γ(1+β)]²\nγ = 2: %.0fπ   γ = 10: %.2g π" % (env["2.0"]["classI_power_sup_pi"], env["10.0"]["classI_power_sup_pi"]), fontsize=6.5)
c.set_ylim(90, 150); c.legend(fontsize=6.3, frameon=False, loc="center left")
c.set_title("(c) Spin lowers the thermal Class I ceiling", fontsize=9, loc="left")

d = ax[1, 0]; Gd = e23["A"]["grid"]; F = e23["A"]["fits"]
for il, col, mk in [("beam", C3, "o"), ("lambertian", C1, "s"), ("isotropic", C2, "^")]:
    rows = [v for v in Gd.values() if v["illum"] == il and v["gamma"] > 1]
    x = [v["X_out"] for v in rows]; y = [F[il]["c0"] + F[il]["c1"] * v["g2b2"] / v["gamma"] ** 2 for v in rows]
    d.loglog(x, y, mk, color=col, ms=3, alpha=0.8, label=f"{il}: rms {F[il]['rel_resid_rms_gamma_ge2'] * 100:.0f} % (γ ≥ 2)")
lim = [0.02, 2e3]; d.loglog(lim, lim, "k-", lw=0.6); d.loglog(lim, [1.5 * v for v in lim], "k:", lw=0.5); d.loglog(lim, [v / 1.5 for v in lim], "k:", lw=0.5)
d.set_xlabel("Monte Carlo escaping gain X_out"); d.set_ylabel("best-fit c₀ + c₁⟨γₑ²βₑ²⟩/γ²")
d.set_title("(d) Two-component law: rms ≈ 20 %, max 56 %", fontsize=9, loc="left"); d.legend(fontsize=6.3, frameon=False, loc="upper left")

e = ax[1, 1]; Cp = e23["C"]; mu = np.array(Cp["beam|static 0.42"]["mu_obs_bin_lo"]) + 0.05
for key, lab, col, ls in [("beam|static 0.42", "static Θ=0.42, beam seeds", C1, "-"), ("beam|moving 8.43/8.905", "infall Θ=8.43 γ=8.9, beam", C3, "-"),
                          ("lambertian|static 0.42", "static Θ=0.42, Lambertian", C1, "--"), ("lambertian|moving 8.43/8.905", "infall, Lambertian", C3, "--")]:
    e.plot(mu, 100 * np.array(Cp[key]["Q_over_I"]), ls, marker="o", ms=2.5, color=col, label=lab)
e.axhline(0, color="k", lw=0.6); e.set_xlabel("escape direction cosine μ_obs"); e.set_ylabel("linear polarization Q/I (%)")
e.set_title("(e) Polarization contrast exists but is small", fontsize=9, loc="left"); e.legend(fontsize=6.3, frameon=False, loc="lower right")

f = ax[1, 2]; RS = e25["results"]
sc = ["nominal", "noise1K", "bias1K+noise1K", "eps_fault-10%", "compound", "compound+pump2%"]
for j, (G, col, need) in enumerate([("22000", C1, 0.63), ("45000", C4, 0.75)]):
    for k2, (ctl, hatch) in enumerate([("neon2", None), ("mpc", "///")]):
        xs = np.arange(len(sc)) + (2 * j + k2 - 1.5) * 0.2
        f.bar(xs, [100 * RS[f"{G}|{s}|{ctl}|m3"]["fault_work_min"] for s in sc], 0.19, color=col, hatch=hatch, edgecolor="white", lw=0,
              label=f"{int(G) // 1000} kW/K · {'NEON v2.0' if ctl == 'neon2' else 'MPC'} (3 K margin)")
    f.axhline(100 * need, color=col, lw=0.8, ls="--")
f.set_ylim(50, 90); f.set_xticks(range(len(sc))); f.set_xticklabels(sc, fontsize=6, rotation=30, ha="right")
f.set_ylabel("fault-window work (% of nominal)"); f.text(4.5, 63.6, "63 % gate", fontsize=6.3, color=C1); f.text(4.5, 75.6, "75 % gate", fontsize=6.3, color=C4)
f.set_title("(f) Bench v2.0: peaks ≤ 390 K, work gates fragile", fontsize=9, loc="left"); f.legend(fontsize=5.8, frameon=False, loc="upper left", ncol=2)
fig.tight_layout()
out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP05_overview.png"); fig.savefig(out, dpi=180); print("wrote", out)
