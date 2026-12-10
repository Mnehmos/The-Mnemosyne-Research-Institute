"""CP14 overview figure from DATA/E67, E68, E71, E72 JSON."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e68, e71, e72 = D("E68_idrissov_and_relativistic_membranes.json"), D("E71_thermal_economics.json"), D("E72_lens_alignment_audit.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
# (a) sharp piecewise bound vs E59 formula
a = ax[0, 0]; Dv = np.geomspace(1.0001, 1e3, 400)
for C, col in [(0.8, "C1"), (2 / 3, "C3"), (1 / 3, "C2")]:
    Ds = (1 - C) ** -0.5
    sharp = np.where(Dv <= Ds, 1 - Dv**-2.0, C * (Dv * np.sqrt(1 - C)) ** (2 * (1 - C) / C))
    e59 = C * (Dv * np.sqrt(1 - C)) ** (2 * (1 - C) / C)
    a.loglog(Dv, sharp, color=col, label=f"sharp bound, C = {C:.3g}"); a.loglog(Dv, e59, color=col, ls=":", lw=1)
    a.plot([Ds], [C], "o", color=col, ms=4)
a.set_ylim(1e-4, 1e6); a.set_xlabel("central clock ratio D"); a.set_ylabel("minimum 2M/R_c")
a.set_title("(a) E67 sharp mass–redshift bound (solid) vs E59 formula (dotted)\nE59 valid only right of the dots, D ≥ (1−C)^−1/2", fontsize=9)
a.legend(fontsize=7)
# (b) Idrissov eq. 33 vs E52 numerics
b = ax[0, 1]
for q, col in [(0.0, "C0"), (0.3, "C1"), (0.5, "C2"), (0.9, "C3")]:
    R = np.linspace(max(2.05, 2 * q + 0.05), 10, 300); x, y = np.sqrt(1 - 2 * q / R), np.sqrt(1 - 2 / R); u = x * y
    b.semilogy(R, (x * x + y * y + u - 3 * u**3) / (4 * u * u * (1 + 3 * u)), color=col, label=f"eq. 33, q = {q}")
    pts = [r for r in e68["A_idrissov_eq33"]["grid"] if r["q"] == q]
    b.plot([r["R_over_M"] for r in pts], [r["eta_crit_E52"] for r in pts], "o", color=col, ms=5, mfc="none")
b.axhline(1, color="gray", lw=0.7); b.set_xlabel("shell radius R/M"); b.set_ylabel("critical dp/dσ")
b.set_title(f"(b) E68: Idrissov eq. 33 (lines) vs E52 potential root (circles)\nmax relative difference {e68['A_idrissov_eq33']['max_rel_diff']:.1e}", fontsize=9)
b.legend(fontsize=7)
# (c) Pareto fronts at fixed Landauer bit rate
c = ax[1, 0]
for s, col in [("MIR", "C0"), ("MIR+FIR", "C1"), ("MIR+FIR+submm", "C3")]:
    fr = [p for p in e71["D_pareto_fixed_bits"][s] if p["d_pc"] > 1e-2]
    c.loglog([p["mass_kg"] for p in fr], [p["d_pc"] for p in fr], "-o", ms=3, color=col, label=s)
c.set_xlabel("radiator mass (kg, 1 kg/m²)"); c.set_ylabel("detection distance (pc)")
c.set_title("(c) E71 stealth vs material at fixed bit rate (T ≤ 1000 K)\nsynthetic sources; NIR/optical surveys not modelled", fontsize=9)
c.legend(fontsize=7)
# (d) alignment windows
d = ax[1, 1]; keys = list(e72["A_E64_reproduction"].keys()); xs = np.arange(len(keys))
d.bar(xs - 0.2, [e72["A_E64_reproduction"][k]["E64_alignment_s"] for k in keys], 0.4, label="E64: Airy core, 1 μm", color="C7")
d.bar(xs + 0.2, [e72["B_geometric_window"][k]["window_s_mu>=10"] for k in keys], 0.4, label="E72: gain ≥ 10 (geometric optics)", color="C0")
d.set_yscale("log"); d.set_xticks(xs); d.set_xticklabels([k.replace("|", "\n") for k in keys], fontsize=7)
d.set_ylabel("alignment window per pass (s)"); d.set_title("(d) E72 audit of lens alignment windows\nco-orbiting antipodal nodes: permanent", fontsize=9)
d.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP14_overview.png"), dpi=150); print("ok")
