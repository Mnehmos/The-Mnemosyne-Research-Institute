"""CP38 figures: FIGURES/CLAUDE-DNUM-CP38_geometry.png and FIGURES/CLAUDE-DNUM-CP38_walls_gravity.png"""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
C = ["#2a6f97", "#c0392b", "#27ae60", "#8e44ad", "#d68910", "#555555"]

c = D("E263_265_switch_combinatorics.json"); q = D("E266_qgc17_energy_audit.json"); x = D("E271_273_extensive_geometry.json")
loc = D("E267_270_locality.json")
fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
a = ax[0, 0]
for i, r in enumerate(c["E264"]["exact"]):
    t = np.array([p[0] for p in r["P_split_t"]]); P = np.array([p[1] for p in r["P_split_t"]])
    a.plot(t, P, color=C[i], label=f"N = {r['N']}"); tt = np.linspace(0, 1.2, 50); a.plot(tt, r["pred"] * tt**2, "--", color=C[i], lw=0.8)
a.set_xlim(0, 10); a.set_ylim(0, 1); a.set_xlabel("t (K0 = 1)"); a.set_ylabel("P_split(t)"); a.set_title("E264 exact split probability vs t² law (dashed)"); a.legend(fontsize=8)
a = ax[0, 1]; rem = c["E264"]["remainder"]
a.plot([r["N"] for r in rem], [r["normA2_over_N2"] for r in rem], "o-", color=C[0]); a.axhline(math.sqrt(3), ls="--", color=C[5], label="√3")
a.set_xlabel("N"); a.set_ylabel("‖A² C_N‖ / N²"); a.set_title("E264c remainder ingredient (√3: post-hoc leading order)"); a.legend()
a = ax[0, 2]; e = q["ensembles"]; labs = []; vals = []; cols = []
for m, k in (("C", "C_mobile_matter_coupling"), ("E", "E_combined_local_matter_thermal")):
    for N in (12, 16):
        for mode, col in (("stale|free", C[1]), ("fresh|free", C[0]), ("fresh|metropolis", C[2])):
            v = e[f"{k}|{mode}|{N}"]; labs.append(f"{m}{N}\n{mode.split('|')[0][:2]}{'-M' if 'metro' in mode else ''}"); vals.append(v["surv"]); cols.append(col)
a.bar(range(len(vals)), vals, color=cols); a.set_xticks(range(len(vals))); a.set_xticklabels(labs, fontsize=7)
a.set_ylabel("strict survival (200 seeds)"); a.set_title("E266 QGC17 audit: stale cache (red) vs corrected")
a = ax[1, 0]; Ns = sorted(int(k) for k in x["E271"]); A_ = [x["E271"][str(N)]["A"]["P_conn"] for N in Ns]; L_ = [x["E271"][str(N)]["L"]["P_conn"] for N in Ns]
a.loglog(Ns, A_, "o", color=C[0], label="adjacency ground state"); a.loglog(Ns, L_, "s", mfc="none", color=C[1], label="Laplacian (uniform labeled)")
cf = x["E271b_fits"]["P_conn"]["coef"]["M2"]; nn = np.array(Ns, float); a.loglog(nn, cf[0] * nn**-0.5 + cf[1] / nn, "-", color=C[5], label="M2 fit (N ≤ 40)")
a.axvline(42, ls=":", color="k"); a.set_xlabel("N"); a.set_ylabel("P(connected)"); a.set_title("E271 symmetric sector, held-out N ≥ 44"); a.legend(fontsize=8)
a = ax[1, 1]; bf = [b for b in loc["E268_bfs"] if b["k_star"] is not None and b["Lmin"] > 3]
for r_, col in ((3, C[0]), (4, C[1])):
    pts = sorted({(b["Lmin"], b["k_star"]) for b in bf if b["r"] == r_})
    if pts: a.plot([p[0] for p in pts], [p[1] for p in pts], "o-", color=col, label=f"background radius r = {r_}")
a.set_xlabel("minimum part size L_min (≈ N/4)"); a.set_ylabel("minimum number of local switches k*"); a.set_title("E268 collective separation order (BFS)"); a.legend()
a = ax[1, 2]; t3 = x["E273"]
for i, p in enumerate(("0.001", "0.01", "0.05")):
    a.loglog(t3[p]["k"], t3[p]["ratio"], "o-", color=C[i], label=f"chord density p = {p}")
a.axhline(1, ls="--", color=C[5]); a.set_xlabel("k"); a.set_ylabel("Γ(k) / ω(k)"); a.set_title("E273 long-wavelength modes overdamped"); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP38_geometry.png"), dpi=130)

w5 = D("E275_reflective_walls.json"); g = D("E277_279_gravity_thermal.json"); e80 = D("E280_expansion_selection.json")
fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
a = ax[0, 0]; sc = w5["scan"]
a.semilogy([r["omega"] for r in sc], [max(r["R"], 1e-6) for r in sc], color=C[0], label="R(ω) composite wall")
a.semilogy([r["omega"] for r in sc], [r["R_star"] for r in sc], "--", color=C[1], label="R* = (k_L − k_H)/(k_L + k_H)")
a.axvline(2.5, ls=":", color=C[5]); a.set_xlabel("ω"); a.set_ylabel("reflection"); a.set_title("E275 linear scattering (m_M = 2.5)"); a.legend(fontsize=8)
a = ax[0, 1]; runs = w5["runs"]
for r in runs:
    col = C[0] if r["omega"] in w5["arms"]["above"] else C[1]
    a.scatter(r["pred_dP_over_E"] * r["E_in"], r["dP_wall"], color=col, s=12 + 60 * r["A"])
lim = max(abs(r["dP_wall"]) for r in runs); a.plot([-lim, lim], [-lim, lim], ":", color=C[5]); a.axhline(0, color="k", lw=0.5); a.axvline(0, color="k", lw=0.5)
a.set_xlabel("linear prediction ΔP (toward heavy > 0)"); a.set_ylabel("measured ΔP_wall"); a.set_title("E275 packets: blue above R*, red below")
a = ax[0, 2]; rows = g["E277"]["rows"]
for sgn, col in ((1, C[0]), (-1, C[1])):
    rr = [r for r in rows if r["side"] == sgn]; a.semilogx([10**-r["k"] for r in rr], [r["y"] for r in rr], "o-", color=col, label=f"g = 4 {'+' if sgn > 0 else '−'} δ")
a.axhline(1 / math.sqrt(2), ls="--", color=C[5]); a.axhline(-1 / math.sqrt(2), ls="--", color=C[5]); a.set_xlabel("δ"); a.set_ylabel("y_wall"); a.set_title("E277 Nariai scaling limit y → ∓1/√2"); a.legend()
a = ax[1, 0]; rr = g["E278"]["rows"]; a.plot([r["g"] for r in rr], [r["lambda_closed"] for r in rr], "o-", color=C[3])
a.set_xlabel("g"); a.set_ylabel("λ (proper-time growth rate)"); a.set_title("E278 unstable radial mode λ = √2 (1 + 3g/4)")
a = ax[1, 1]; cl = g["E279"]["classical"]; a.plot([c_["Lambda"] for c_ in cl], [c_["dP_cl"] for c_ in cl], "o-", color=C[4], label="classical equipartition ΔP_cl(Λ)")
a.axhline(g["E279"]["dP"], ls="--", color=C[0], label="quantum ΔP (Bose)"); a.set_xlabel("cutoff Λ"); a.set_ylabel("ΔP at T = 2.5"); a.set_title("E279 cutoff dependence"); a.legend(fontsize=8)
a = ax[1, 2]; S = e80["summary"]; Hs = [0.0, 0.001, 0.003, 0.01]
a.errorbar(range(4), [S[str(h)]["delta_common"][0] for h in Hs], yerr=[S[str(h)]["delta_common"][1] for h in Hs], fmt="o--", color=C[0], label="registered as executed +30→+99 (H=0.01: +60)")
PH = D("E280_posthoc_window.json")["summary"]
a.errorbar(range(4), [PH[str(h)]["delta_30_60"][0] for h in Hs], yerr=[PH[str(h)]["delta_30_60"][1] for h in Hs], fmt="s-", color=C[1], label="post hoc common +30→+60")
a.set_xticks(range(4)); a.set_xticklabels([str(h) for h in Hs]); a.set_xlabel("Hubble rate H"); a.set_ylabel("Δ light fraction"); a.set_title("E280 expansion vs selection"); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP38_walls_gravity.png"), dpi=130)
print("figures written")
