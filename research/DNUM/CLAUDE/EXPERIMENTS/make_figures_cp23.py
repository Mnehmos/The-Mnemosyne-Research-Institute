"""CP23 overview: (a) kappa ladder of certified configurations, (b) best three-layer profile, (c) E112e/f seed scatter,
(d) E113b profile-gradient radial sound speed."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
from E112ef_constant_compactness_layers import decode
from E113b_profile_causality import const_x_case
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
K0 = 4 / (5 * np.log(5))
ef = D("E112ef_constant_compactness_layers.json"); ext = D("E112f_extended_seeds.json"); sat = D("E112e_saturated_limit.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
a = ax[0, 0]
best3 = [r for r in ef["rows"] if r["n_layers"] == 3 and r["seed"] == 3][0]
strict3 = min((r for r in ef["rows"] + ext["rows"] if r["backed_off"] and r["backed_off"]["certificate"]["all_margins_positive"]),
              key=lambda r: r["backed_off"]["kappa"])
lad = [("4/(5 ln 5) (refuted conjecture)", K0, "k"), ("PRS08 closed form (interval)", 0.4950722849068980, "#9467bd"),
       ("CP22 strict-interior certificate", 0.4945242, "#7f7f7f"),
       ("1 layer, strict interior (interval)", min(r["backed_off"]["kappa"] for r in ef["rows"] if r["n_layers"] == 1), "#1f77b4"),
       (f"{strict3['n_layers']} layers, strict interior (interval)", strict3["backed_off"]["kappa"], "#2ca02c"),
       ("1 layer saturated optimum κ₁*", float(sat["kappa_star"]), "#1f77b4"),
       ("E104 non-constant envelope", 0.49420156882, "#ff7f0e"),
       ("3 layers saturated (interval, margin 1e-16)", best3["kappa"], "#d62728")]
for i, (n, k, c) in enumerate(lad):
    a.barh(i, k - 0.4935, left=0.4935, color=c); a.text(k + 0.00003, i, f"{k:.7f}", va="center", fontsize=7)
a.set_yticks(range(len(lad))); a.set_yticklabels([l[0] for l in lad], fontsize=7); a.set_xlim(0.4935, 0.4977); a.set_xticks([0.494, 0.495, 0.496, 0.497])
a.set_xlabel("κ = M_p/(R_c ln D)"); a.set_title("(a) κ ladder: every entry below 4/(5 ln 5) satisfies the DEC", fontsize=9)
b = ax[0, 1]
c = decode(np.array(best3["params"]), 3)
for L in c["layers"]:
    x, z0, S, lam = L["x"], L["z0"], L["S"], L["lam"]
    s, _, _ = const_x_case(x, z0, lam, S, 200)
    one = 1 - x; bb = np.sqrt(4 * lam * x * one); C = (x + z0 - bb) / (x + z0 + bb); E = np.exp(-bb * s / one)
    z = bb * (1 + C * E) / (1 - C * E) - x; r = L["R_in"] * np.exp(s)
    b.plot(r, np.full_like(r, x), c="#1f77b4", lw=2); b.plot(r, z, c="#2ca02c", lw=2); b.plot(r, lam * x * np.ones_like(r), "--", c="#d62728")
    b.axvline(L["R_in"], c="gray", lw=2, alpha=0.4)
b.axvline(c["layers"][-1]["R_out"], c="gray", lw=2, alpha=0.4)
b.plot([], [], c="#1f77b4", lw=2, label="u = 8πr²ρ = x"); b.plot([], [], c="#2ca02c", lw=2, label="z = 8πr²p_r")
b.plot([], [], "--", c="#d62728", label="v = 8πr²p_t ≈ u"); b.set_xlabel("r / R_c"); b.legend(fontsize=7)
b.set_title(f"(b) best 3-layer configuration: κ = {best3['kappa']:.7f}, D = {best3['D']:.3f}", fontsize=9)
cc = ax[1, 0]
for rows, off in ((ef["rows"], 0), (ext["rows"], 0.15)):
    for r in rows:
        cc.plot(r["n_layers"] + off, r["kappa"], "o", c="#d62728" if r["certificate_raw"]["all_margins_positive"] else "#ff7f0e", ms=5)
cc.plot([], [], "o", c="#d62728", label="interval-certified (exact decimal parameters)")
cc.plot([], [], "o", c="#ff7f0e", label="saturated; margin ~ −1e-16 after rounding")
cc.axhline(0.49420156882, c="k", ls=":", label="E104 0.494202"); cc.set_xticks([1, 2, 3, 4]); cc.set_xlabel("number of constant-x layers")
cc.set_ylabel("κ"); cc.legend(fontsize=7); cc.set_title("(c) E112e/f: multimodal; 3 layers beat E104, search not converged", fontsize=9)
dd = ax[1, 1]
for (x, z0, lam, S), lab in (((0.889, 0.44, 0.99, 0.087), "PRS08 closed form"),
                             ((float(sat["x_star"]), float(sat["z0"]), 1.0, float(sat["S_star"])), "κ₁* saturated optimum")):
    s, cr2, _ = const_x_case(x, z0, lam, S); dd.plot(np.exp(s), cr2, lw=2, label=lab)
dd.axhline(1, c="k", lw=1); dd.text(1.002, 1.05, "c² = 1", fontsize=8); dd.set_ylim(0, 4.5)
dd.set_xlabel("r / R_c"); dd.set_ylabel("dp_r/dρ along the profile"); dd.legend(fontsize=7)
dd.set_title("(d) E113b: barotropic reading needs dp_r/dρ = 1.5–4 (superluminal)", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP23_overview.png"), dpi=150); print("ok", strict3["n_layers"], strict3["seed"], strict3["backed_off"]["kappa"])
