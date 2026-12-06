"""CP13 figure: (a) E59 cavity mass bound vs D with E52 points; (b) E60 fluid-shell growth rates and solid-shell thickness;
(c) E61 deposition penalty vs specific angular momentum at a = 0.998; (d) E63 detection distance vs T by survey set."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e59, e60, e61, e63 = D("E59_cavity_scaling_law.json"), D("E60_nonradial_shell_stability.json"), D("E61_energy_ledger_reconciliation.json"), D("E63_thermal_blind_spots.json")
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a0 = ax[0, 0]; Dv = np.geomspace(2, 1e4, 200)
for cls, C, col in [("DEC", 0.8, "C1"), ("causal_stable", 2 / 3, "C3"), ("collisionless", 1 / 3, "C2")]:
    Mb = (C / 2) * (Dv * np.sqrt(1 - C)) ** (2 * (1 - C) / C) * c**2 / G / Msun
    a0.plot(Dv, Mb, "-", color=col, label=f"bound, C = {C:.3g}: M ∝ D^{2*(1-C)/C:.2g}")
    pts = [(int(k.split("D=")[1]), v["M_E52_Msun"]) for k, v in e59["B_E52_vs_bound"].items() if k.startswith(cls + "|")]
    a0.plot(*zip(*pts), "o", color=col, ms=5)
a0.set_xscale("log"); a0.set_yscale("log"); a0.set_ylim(1e-5, 1e9); a0.set_xlabel("central clock ratio D"); a0.set_ylabel("minimum mass for a 1 m core (M⊙)")
a0.set_title("(a) E59 mass–redshift bound (lines) vs E52 stacks (dots)", fontsize=9); a0.legend(fontsize=7)
b0 = ax[0, 1]
import importlib.util
spec = importlib.util.spec_from_file_location("e60", os.path.join(ROOT, "CLAUDE", "EXPERIMENTS", "E60_nonradial_shell_stability.py"))
src = open(spec.origin).read().split("V = {}")[0]; ns = {"__file__": spec.origin}; exec(src, ns)
for Mc, col in [(0.0, "C0"), (1.0, "C1"), (10.0, "C3")]:
    ls = np.arange(2, 31); g2 = [ns["growth"](ns["system"]([1.0], [1.0], l, 2.0, Mc)[0])[0] for l in ls]
    b0.plot(ls, g2, "o-", ms=3, color=col, label=f"fluid shell, M_c/m = {Mc:g}")
b0.set_yscale("log"); b0.set_xlabel("multipole l"); b0.set_ylabel("growth rate² (G m/R³ units)")
sh = e60["B_solid_shell"]
b0.set_title("(b) E60 Newtonian shells: fluid unstable for all l ≥ 2;\nsolid needs h/R ≥ " +
             ", ".join(f"{v['h_over_R_min']:.3g}" for v in sh.values()) + " at ε = 0.1, 0.01, 0.001", fontsize=8.5)
b0.legend(fontsize=7)
c0 = ax[1, 0]; P = e61["C_penalty"]["a=0.998"]; ls = np.linspace(-7.5, 2.5, 200)
f = 1 - (1 - P["Omega_H"] * ls) * P["factor_1_over_4kappaMirr"]
c0.plot(ls, f, "k-")
for key, lab, col in [("l0_isotropic_or_polar", "isotropic / polar", "C0"), ("photons_equatorial_beam_mean", "equatorial beam (mean)", "C3"),
                      ("photons_prograde_grazing", "prograde grazing photons", "C2"), ("matter_from_rest_prograde_marginal", "matter, prograde marginal", "C1")]:
    l = {"l0_isotropic_or_polar": 0, "photons_equatorial_beam_mean": P["mean_xi"], "photons_prograde_grazing": P["xi_max"],
         "matter_from_rest_prograde_marginal": 2 * (1 + np.sqrt(1 - 0.998))}[key]
    c0.plot(l, P[key], "o", color=col, label=f"{lab}: {P[key]:.2f}")
c0.axhline(0, color="grey", lw=0.6); c0.set_xlabel("specific angular momentum l = dJ/dE of the deposit"); c0.set_ylabel("Δ(M − M_irr) per unit energy deposited")
c0.set_title("(c) E61 heat-deposition penalty, a = 0.998", fontsize=9); c0.legend(fontsize=7)
d0 = ax[1, 1]; Ts = np.array(e63["T_grid"])
for s, col in [("MIR", "C0"), ("MIR+FIR", "C1"), ("MIR+FIR+submm", "C3")]:
    for fp, ls_ in [(1, "-"), (10, ":")]:
        y = np.array(e63["A_blind_spots"][f"P=1e+26|fplane={fp}|{s}"]["dmax_curve_pc"]); y[y <= 0] = np.nan
        d0.plot(Ts, y, ls_, color=col, label=f"{s}" + (" (plane ×10)" if fp == 10 else ""))
d0.set_xscale("log"); d0.set_yscale("log"); d0.set_ylim(1, 1e5); d0.set_xlabel("radiator temperature (K)"); d0.set_ylabel("detection distance for 1e26 W (pc)")
d0.set_title("(d) E63 thermal blind spots (synthetic sources, real limits)", fontsize=9); d0.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP13_overview.png"), dpi=150)
