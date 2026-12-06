"""CP22 overview figure: (a) E104 run 3 kappa by job vs 4/(5 ln 5) with E112b verdicts, (b) strict-interior certificate profiles,
(c) E107 round-off erratum, (d) E117 inflow needed vs assumed."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
from E112c_einstein_tensor_check import profiles
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
K0 = 4 / (5 * np.log(5))
v = D("E112b_verify_E104_candidates.json"); c = D("E112c_einstein_tensor_check.json")
e107 = D("E107_host_evolution_closure.json"); e107v1 = D("E107_host_evolution_closure_v1_roundoff.json"); e117 = D("E117_starved_bz_hosts.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
a = ax[0, 0]
fams = ["free", "tension", "pressure", "stiff"]; col = {"COUNTEREXAMPLE": "#d62728", "not a counterexample": "#ff7f0e"}
for r in v["rows"]:
    x = fams.index(r["family"]) + (r["seed"] - 2) * 0.12
    a.plot(x, r["kappa_independent"], "o", ms=7, c=col.get(r["verdict"], "#1f77b4"))
a.plot([], [], "o", c="#d62728", label="verified counterexample (E112b + E112c)")
a.plot([], [], "o", c="#ff7f0e", label="κ < κ₀ but a parameter on its bound (excluded by pre-set rule)")
a.plot([], [], "o", c="#1f77b4", label="admissible, κ ≥ κ₀")
cert = [r for r in c["rows"] if str(r["seed"]).startswith("3-cert")][0]
a.axhline(K0, c="k", lw=1.2, label="4/(5 ln 5) = 0.497068 (conjecture)")
a.axhline(cert["kappa"], c="#2ca02c", ls="--", lw=1, label=f"strict-interior certificate {cert['kappa']:.6f}")
a.set_xticks(range(4)); a.set_xticklabels([f + "\nenvelope" for f in fams], fontsize=8); a.set_ylim(0.4935, 0.4976)
a.set_ylabel("κ = M_p/(R_c ln D)"); a.legend(fontsize=6.5, loc="center left")
a.set_title("(a) E104 run 3 + E112b: conjecture κ_DEC = 4/(5 ln 5) refuted", fontsize=9)
b = ax[0, 1]
sol, mats, S, t_out, x1, z1 = profiles(cert["params"], "free")
s = np.linspace(0, S, 400); X, Z, _ = sol.sol(s); UV = np.array([mats(si, zi) for si, zi in zip(s, Z)])
r_ = np.exp(s)
b.plot(r_, UV[:, 0], c="#1f77b4", lw=2, label="u = 8πr²ρ"); b.plot(r_, Z, c="#2ca02c", lw=2, label="z = 8πr²p_r")
b.plot(r_, UV[:, 1], c="#d62728", lw=1.5, ls="--", label="v = 8πr²p_t"); b.plot(r_, X, c="k", lw=1, label="x = 2m/r")
b.axvline(1, c="gray", lw=3, alpha=0.4); b.axvline(np.exp(S), c="gray", lw=3, alpha=0.4)
b.text(1.002, 0.05, "inner shell\nP/σ = 0.998", fontsize=7); b.text(np.exp(S) - 0.03, 0.05, "outer shell\nP/σ = 0.990", fontsize=7)
b.set_xlabel("r / R_c"); b.legend(fontsize=7, loc="center right")
b.set_title(f"(b) certificate: thin envelope with p_t ≈ ρ; D = {cert['D']:.3f} > 5", fontsize=9)
cc = ax[1, 0]
names = [r["name"][:28] for r in e107["rows"]]
d1 = [abs(r["dM_Mearth"]) for r in e107v1["rows"]]; d2 = [abs(r["dM_Mearth"]) for r in e107["rows"]]
ex = [abs(r["expected_dM_kg_first_order"]) / 5.9722e24 for r in e107["rows"]]
idx = [2, 4]
for j, i in enumerate(idx):
    cc.bar(j - 0.25, d1[i], 0.25, color="#ff7f0e", label="v1 (absolute M, J)" if j == 0 else None)
    cc.bar(j, d2[i], 0.25, color="#2ca02c", label="v2 (offsets)" if j == 0 else None)
    cc.bar(j + 0.25, ex[i], 0.25, color="#7f7f7f", label="P t / c²" if j == 0 else None)
    cc.text(j - 0.25, d1[i] + 0.01, f"{d1[i]:.3f}", ha="center", fontsize=7); cc.text(j, d2[i] + 0.01, f"{d2[i]:.4f}", ha="center", fontsize=7)
cc.set_xticks(range(2)); cc.set_xticklabels(["1e9 M☉ sink only", "10 M☉ BZ source (|ΔM|)"], fontsize=8)
cc.set_ylim(5.7, 6.05); cc.set_ylabel("|ΔM| per Gyr (M⊕)"); cc.legend(fontsize=7)
cc.set_title("(c) E107 erratum CL-160-ERR: v1 +1.1 % was float round-off (ΔM/M ~ 2e-14)", fontsize=8.6)
dd = ax[1, 1]
rows = [r for r in e117["rows"] if r["M_Msun"] == 1e9]
for a_, m in zip((0.5, 0.9, 0.99), ("o", "s", "^")):
    lam = [r["lambda_min"] for r in rows if r["a"] == a_]
    dd.semilogy([a_] * len(lam), lam, m, c="#1f77b4", ms=6)
dd.axhspan(1e-7, 1e-5, color="#2ca02c", alpha=0.25, label="E106 assumed natural inflow")
dd.plot([], [], "o", c="#1f77b4", label="MAD inflow needed for 1e26 W (k, φ ranges)")
dd.set_xlabel("spin a"); dd.set_ylabel("Eddington ratio λ"); dd.set_ylim(1e-17, 1e-3); dd.legend(fontsize=7)
dd.set_title("(d) E117: 1e9 M☉ BZ host — flux supply not binding (≥ 7 orders)", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP22_overview.png"), dpi=150)
print("ok")
