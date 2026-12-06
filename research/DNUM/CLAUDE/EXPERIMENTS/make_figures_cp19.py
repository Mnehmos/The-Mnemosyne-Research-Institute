"""CP19 overview figure: (a) CL-127 sharpness and stability; (b) E89 acquired fuel under uncertainty; (c) E90 capture vs radiator radius; (d) E92 bounce transfer."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
d86, d87, d88, d89, d90, d92 = (D("E86_CL127_standalone_verification.json"), D("E87_cavity_radius_coefficient.json"), D("E88_access_volume_strength_stability.json"),
                                D("E89_industrial_optimizer_audit.json"), D("E90_industrial_observability_attribution.json"), D("E92_bounce_perturbation_transfer.json"))
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
a = ax[0, 0]
rows = d86["E_sharp_stiff_family"]["rows"]
L = [r["lnD"] for r in rows]; R = [r["ratio"] for r in rows]
a.plot(L, R, "o-", c="#2e86c1", ms=3, label="causal stiff stars p = ρ − ρ_s: ln D/(2√2∫dM_p/r)")
fm = d88["D_stability"]["first_mass_max"]
a.axvline(fm["lnD"], color="#c0392b", ls="--", lw=1); a.text(fm["lnD"] * 1.05, 0.15, "radially unstable →\n(first mass maximum)", fontsize=7, color="#c0392b")
a.axhline(1, color="k", lw=1); a.text(3, 1.02, "theorem: ratio ≤ 1 (sharp)", fontsize=7)
kap = [(r["lnD"], r["ratio_fine"]) for r in d87["B_full_GR_search"] if r.get("ratio_fine")]
if kap:
    a2 = a.twinx(); a2.plot(*zip(*kap), "s", c="#8e44ad", ms=5, label="best admissible M_p/(R_c ln D) found (E87)")
    a2.axhline(1 / (2 * np.sqrt(2)), color="#8e44ad", ls=":", lw=1, label="proved κ ≥ 0.354"); a2.axhline(d87["A_weak_field_LP"]["richardson_limit"], color="#8e44ad", ls="-.", lw=1, label="weak-field κ = 0.904")
    a2.set_ylabel("M_p/(R_c ln D)  [purple]", fontsize=8, color="#8e44ad"); a2.set_ylim(0, 2.2); a2.legend(fontsize=6.5, loc="lower right")
a.set_xscale("log"); a.set_ylim(0, 1.1); a.set_xlabel("ln D"); a.set_ylabel("CL-127 ratio"); a.legend(fontsize=6.5, loc="upper left")
a.set_title("(a) Sharpness, stability and the cavity-radius constant", fontsize=9.5)
b = ax[0, 1]
arch = list(d89["summary"].keys())
for i, k in enumerate(arch):
    q = d89["summary"][k]["acquired_fuel_kg_yr"]; n = d89["summary"][k]["natural_consumption_kg_yr"]
    lo, mid, hi = max(q["p5"], 1e12), max(q["p50"], 1e12), max(q["p95"], 1e12)
    b.errorbar([i - 0.12], [mid], yerr=[[mid - lo], [hi - mid]], fmt="o", c="#c0392b", capsize=3, label="acquired fuel (5–95 %)" if i == 0 else None)
    if n["p50"] > 0:
        b.errorbar([i + 0.12], [n["p50"]], yerr=[[n["p50"] - max(n["p5"], 1e12)], [n["p95"] - n["p50"]]], fmt="s", c="#2e86c1", capsize=3,
                   label="natural consumption (star burn / host spin)" if k in ("stellar",) else None)
b.set_xticks(range(len(arch))); b.set_xticklabels([k.replace("_", "\n") for k in arch], fontsize=7)
b.set_yscale("log"); b.set_ylabel("kg / yr"); b.set_ylim(1e12, 1e21); b.legend(fontsize=6.5)
b.set_title("(b) E89: fuel under 20 000-draw uncertainty (zeros plotted at 1e12)", fontsize=9.5)
c_ = ax[1, 0]
cr = d90["A_physical_capture"]["rows"]
x = [r["r_over_rg"] for r in cr]
c_.loglog(x, [r["captured_fraction"] for r in cr], "o-", c="k", label="captured fraction")
c3 = c_.twinx(); c3.loglog(x, [r["T_at_infinity_K"] for r in cr], "s--", c="#d68910", label="radiator T at infinity")
c3.set_ylabel("T_∞ [K]", color="#d68910", fontsize=8)
c_.set_xlabel("radiator radius / r_g (12 M☉ host, 3×10²⁶ W)"); c_.set_ylabel("fraction captured by the hole")
c_.set_title("(c) E90: physical capture forces hot (EUV/X-ray) radiators", fontsize=9.5); c_.legend(fontsize=7, loc="lower left"); c3.legend(fontsize=7, loc="upper right")
dd = ax[1, 1]
br = d92["bogoliubov"]
dd.loglog([r["k"] for r in br], [max(r["beta2"], 1e-20) for r in br], "o-", c="#28b463"); dd.axhspan(1e-21, 1e-10, color="0.9", zorder=0); dd.text(0.04, 1e-17, "below numerical floor (~1e-10)", fontsize=7, color="0.4")
dd.set_xlabel("comoving k (bounce units)"); dd.set_ylabel("|β_k|²")
dd.set_title("(d) E92: mode mixing through an effective LQC bounce", fontsize=9.5); dd.set_ylim(1e-20, 1e3)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP19_overview.png"), dpi=150); print("ok")
