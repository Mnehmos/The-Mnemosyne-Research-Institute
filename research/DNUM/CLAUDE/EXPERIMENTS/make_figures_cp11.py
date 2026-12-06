"""CP11 figure: (a) E46 thin-shell stability threshold eta_crit vs cavity D; (b) E47 station-keeping delta-v vs D;
(c) E45 multichannel 5-sigma thresholds; (d) E50 survival of the high-N, high-P corner by survey set."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e45, e46, e47, e50 = D("E45_multichannel_identifiability.json"), D("E46_cavity_stability.json"), D("E47_orbit_control.json"), D("E50_fermi_selection_farIR.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
# (a)
a0 = ax[0, 0]; cur = e46["A_thin_shell_dynamics"]["eta_crit_curve"]
R = np.array(cur["R0"]); ec = np.array(cur["eta_crit"]); Dv = 1 / np.sqrt(1 - 2 / R)
a0.plot(Dv, ec, "C0-", label="thin shell, flat interior: stable above curve")
a0.axhline(1, color="k", ls="--", lw=0.8, label="η = dp/dσ = 1")
A = e46["A_thin_shell_dynamics"]
a0.axvline(A["D_max_stable_causal"], color="C3", ls=":", label=f"causal & stable: D ≤ {A['D_max_stable_causal']:.2f}")
a0.axvline(5, color="C1", ls=":", label="static DEC limit D = 5")
a0.axvline(e46["B_einstein_cluster_shell"]["D_max_stable"], color="C2", ls="-.",
           label=f"collisionless shell stable: D ≤ {e46['B_einstein_cluster_shell']['D_max_stable']:.2f}")
a0.set_yscale("log"); a0.set_xlabel("interior clock ratio D"); a0.set_ylabel("critical η for radial stability")
a0.set_title("(a) cavity stability (E46)", fontsize=9); a0.legend(fontsize=7)
# (b)
b0 = ax[0, 1]
for sig, col in [(1e-3, "C0"), (1.0, "C3")]:
    for ne, ls in [(1e5, "-"), (1e7, "--")]:
        pts = sorted([(cse["D"], cse["dv_per_proper_yr"]) for cse in e47["sgr_cases"]
                      if cse["sigma_m"] == sig and cse["n_e_cm3"] == ne and cse["A_over_m"] == 1e-4 and cse["v_rel_c"] == 0.1])
        p = np.array(pts); b0.plot(p[:, 0], p[:, 1], "o" + ls, color=col, ms=4,
                                   label=f"σ_nav = {sig:g} m, n_e = {ne:g} cm⁻³ (A/m = 1e-4)")
hv = e47["hover_comparison"]; hD = [5.8, 43, 185]
b0.plot(hD, [hv[f"D={d}"]["dv_per_proper_yr"] for d in hD], "k^-", label="hovering (static) at the same lapse, Schwarzschild")
b0.axhline(1e7, color="grey", lw=0.6); b0.text(4.2, 1.3e7, "fusion exhaust speed 1e7 m/s", fontsize=7, color="grey")
b0.set_xscale("log"); b0.set_yscale("log"); b0.set_xlabel("clock ratio D (Sgr A*)"); b0.set_ylabel("Δv per proper year [m/s]")
b0.set_title("(b) station keeping on unstable orbits (E47)", fontsize=9); b0.legend(fontsize=6.5)
# (c)
c0 = ax[1, 0]; envs = ["RIAF", "MAD", "AGN", "DUSTY", "SEDD"]; sets = ["S", "S+V", "S+C", "S+P+V+C"]
x = np.arange(len(envs)); w = 0.2
for i, sname in enumerate(sets):
    med = [e45["results"][f"{e}|Tw=300|{sname}"]["f5_median"] for e in envs]
    c0.bar(x + (i - 1.5) * w, np.log10(med), w, label=sname)
c0.set_xticks(x); c0.set_xticklabels(envs, fontsize=8); c0.set_ylabel("log10 f₅ (Tw = 300 K, median of 3 hosts)")
c0.set_title("(c) multichannel identifiability (E45; S spectrum, V variability, C core, P polarisation)", fontsize=8.5)
c0.legend(fontsize=7)
# (d)
d0 = ax[1, 1]; runs = list(e50["runs"].keys())
sv = [e50["runs"][r]["hiNP_survival"] for r in runs]
d0.barh(np.arange(len(runs)), sv, color="C4"); d0.set_yticks(np.arange(len(runs))); d0.set_yticklabels(runs, fontsize=7)
for i, v in enumerate(sv): d0.text(max(v, 0) + 0.01, i, f"{v:.3f}", va="center", fontsize=8)
d0.set_xlabel("survival of log N > 2, log P > 30 W corner"); d0.set_xlim(0, 1)
d0.set_title("(d) Fermi model with selection functions and far-IR (E50)", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP11_overview.png"), dpi=150)
