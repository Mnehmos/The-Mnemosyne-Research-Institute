"""CP17 overview figure from DATA/E82_principal_PR02_verification.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E82_principal_PR02_verification.json")))
fam = d["families"]; rows = d["random_rows_sample"]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
a = ax[0]
rr = [(r["lnD"], r["CL127_ratio"]) for r in rows if r.get("CL127_ratio")]
a.scatter(*zip(*rr), s=10, c="#7a8ca6", label="random DEC profiles (tension allowed)")
groups = {"E74": ("#c0392b", "o"), "collisionless": ("#2e86c1", "s"), "positive": ("#28b463", "^"), "stiff": ("#8e44ad", "D"), "layered": ("#d68910", "v")}
for gname, (col, mk) in groups.items():
    pts = [(v["lnD"], v["CL127_ratio"]) for k, v in fam.items() if k.startswith(gname)]
    if pts: a.scatter(*zip(*pts), s=36, c=col, marker=mk, label=gname, edgecolor="k", lw=0.4)
n = np.arange(1, 8); a.plot(1.6094 * n, np.full(n.size, 1.6094 / (2 * np.sqrt(2) * 0.8)), "k:", lw=1, label="separated DEC thin shells (D = 5ⁿ)")
a.axhline(1, color="k", lw=1); a.set_xscale("log"); a.set_ylim(0, 1.1)
a.set_xlabel("ln D"); a.set_ylabel("ln D / (2√2 ∫dM_p/r)")
a.set_title("(a) Candidate CL-127: ratio ≤ 1 (no violations)", fontsize=10); a.legend(fontsize=7, loc="lower right")
b = ax[1]
e = sorted([v for k, v in fam.items() if k.startswith("E74")], key=lambda v: v["lnD"])
L = np.array([v["lnD"] for v in e])
b.loglog(L, [v["W"] for v in e], "o-", c="#c0392b", label="W = ∫dm/(1−x)  (E74)")
b.loglog(L, [v["Mp"] for v in e], "s-", c="#2e86c1", label="M_p  (E74)")
b.loglog(L, [v["M"] for v in e], "^-", c="#28b463", label="ADM M  (E74)")
LL = np.logspace(np.log10(L.min()), np.log10(L.max()), 50)
b.loglog(LL, LL / 2, "k--", lw=1, label="PR02: W ≥ R_c ln D / 2 (proved)")
b.loglog(LL, LL / (2 * np.sqrt(2)), "k:", lw=1, label="CL-127 ⇒ M_p ≥ R_c ln D /(2√2) (conjecture)")
b.set_xlabel("ln D"); b.set_ylabel("mass measures / R_c (geometrized)")
b.set_title("(b) Resource measures of the radial-tension family", fontsize=10); b.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP17_overview.png"), dpi=160)
print("ok")
