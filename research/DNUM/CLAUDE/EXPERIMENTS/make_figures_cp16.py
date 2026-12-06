"""CP16 figure from DATA/E81 JSON: proper-mass cost of redshift."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E81_principal_PR01_verification.json")))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
a = ax[0]; L = np.linspace(0, 420, 300)
for q, ls in [(10.0, "-"), (np.e**1.79, "--")]:
    a.plot(L, np.sqrt(1 + (L / np.log(q))**2), ls=ls, color="k", lw=1, label=f"PR01 restricted bound, ln q = {np.log(q):.2f}")
C = d["C_E74_proper_mass"]
a.plot([v["lnD"] for v in C.values()], [v["Mp_over_M"] for v in C.values()], "o", color="C3", label="E74 tension configurations (non-constant C)")
a.set_xlabel("ln D"); a.set_ylabel("M_proper / M_ADM"); a.set_yscale("log"); a.legend(fontsize=7)
a.set_title("(a) CL-114 configurations pay in proper mass (∝ ln D), but fall\nbelow the PR01 bound evaluated with their matter extent", fontsize=9)
b = ax[1]; R = d["D_random_tension_profiles"]["rows"]
b.plot([r["I1"] for r in R], [r["lnD"] for r in R], ".", color="C0", label="random DEC profiles (tension allowed)")
b.plot([v["I1"] for v in C.values()], [v["lnD"] for v in C.values()], "o", color="C3", label="E74 configurations")
m = max(max(r["I1"] for r in R), 700); b.plot([0.1, m], [0.1, m], color="gray", lw=0.8, label="ln D = I1")
b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel("I1 = ∫√(x/(1−x)) d ln m − ½ ln(1−x_max)"); b.set_ylabel("ln D")
b.set_title("(b) Candidate general inequality ln D ≤ I1 (no violations)", fontsize=9); b.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP16_overview.png"), dpi=150); print("ok")
