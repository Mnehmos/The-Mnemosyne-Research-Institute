"""CLAUDE-DNUM CP40 figures: FIGURES/CLAUDE-DNUM-CP40_geometry.png (E293, E294, E298, E301) and
FIGURES/CLAUDE-DNUM-CP40_environments.png (E295, E296, E297, E299). Panels whose data file is absent are left blank with a note."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
C = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def D(f):
    p = os.path.join(ROOT, "DATA", f)
    return json.load(open(p)) if os.path.exists(p) else None


def blank(ax, msg):
    ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=9); ax.set_xticks([]); ax.set_yticks([])


def geometry():
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    d = D("E293_formation.json")
    if d and "census" in d:
        w = d["census"]["w"]; ns = sorted(int(k) for k in w)
        ax[0, 0].semilogy(ns, [w[str(n)] for n in ns], ".", color=C[0], ms=4, label="w_n = Σ 1/|Aut| (tori + Klein)")
        a2 = ax[0, 0].twinx(); Ns = sorted(int(k) for k in d["P1"]); a2.plot(Ns, [d["P1"][str(N)]["P1"] for N in Ns], "o-", color=C[1], label="P₁(N)")
        a2.axhline(0.5, color=C[1], ls=":", lw=0.8); a2.set_ylabel("P₁(N): single component among E_loc = 0", color=C[1]); a2.set_ylim(0, 1)
        ax[0, 0].set_xlabel("n"); ax[0, 0].set_ylabel("w_n"); ax[0, 0].legend(fontsize=7, loc="upper left")
        ax[0, 0].set_title("E293 zero-energy census (thermodynamics)")
        if "pt" in d:
            for r in d["pt"]: a2.plot(r["N"], r["E_best"] / r["N"], "x", color="k")
    else: blank(ax[0, 0], "E293 pending")
    e = D("E294_reversible_kernel.json")
    if e and "exact" in e:
        for k, f in enumerate(e["exact"]):
            for kern, mk in (("sym", "o"), ("naive", "s")):
                rs = [r for r in f["rows"] if r["cap"] == "N" and r["beta"] == 0.0 and r["kernel"] == kern]
                ax[0, 1].semilogy([r["xi"] for r in rs], [max(r["P_conn_stationary"], 1e-16) for r in rs], mk + "-", color=C[k],
                                  label=f"{f['family']} {kern}", mfc="none" if kern == "naive" else C[k])
            ax[0, 1].axhline(f["rows"][0]["P_conn_boltz"] if False else [r for r in f["rows"] if r["cap"] == "N" and r["beta"] == 0.0][0]["P_conn_boltz"], color=C[k], ls=":", lw=0.8)
        ax[0, 1].set_xlabel("ξ"); ax[0, 1].set_ylabel("stationary P(connected), β = 0"); ax[0, 1].legend(fontsize=7)
        ax[0, 1].set_title("E294 exact: k_s keeps π_B (dotted); naive kernel fragments")
        a3 = ax[0, 1].inset_axes([0.55, 0.12, 0.4, 0.3])
        for k, f in enumerate(e["exact"]):
            xs = [0.5, 1.0, 2.0]; a3.semilogy(xs, [f["gap_ratio"][str(x)] for x in xs], "o-", color=C[k], ms=3)
        a3.set_title("gap(ξ)/gap(uniform)", fontsize=7); a3.tick_params(labelsize=6)
    else: blank(ax[0, 1], "E294 exact pending")
    if e and "torus" in e:
        for k, kern in enumerate([("uniform", 0.0), ("sym", 0.5), ("sym", 1.0), ("sym", 2.0)]):
            rs = [r for r in e["torus"] if r["kernel"] == kern[0] and r["xi"] == kern[1]]
            for j, r in enumerate(rs):
                ax[0, 2].plot([q["prop"] / 1024 for q in r["rows"]], [q["mean_d_ratio"] for q in r["rows"]], color=C[k], lw=1,
                              label=(f"{kern[0]} ξ={kern[1]}" if j == 0 else None))
        ax[0, 2].set_xlabel("proposals / N"); ax[0, 2].set_ylabel("⟨d⟩/⟨d⟩₀ (metric preservation)"); ax[0, 2].legend(fontsize=7)
        ax[0, 2].set_title("E294c 32×32 torus, β = 0 (all runs stay connected)")
    else: blank(ax[0, 2], "E294 torus pending")
    q = D("E298_beyond_symmetric.json")
    if q:
        fam = q["families"]; x = np.arange(len(fam))
        for k, (key, lab) in enumerate((("Pbar_disc", "labelled start P̄_disc"), ("P_mc", "microcanonical"), ("Pbar_disc_symmetric_start", "symmetric-sector P̄_disc"))):
            ax[1, 0].bar(x + 0.27 * (k - 1), [f[key] for f in fam], 0.27, color=C[k], label=lab)
        ax[1, 0].set_xticks(x); ax[1, 0].set_xticklabels([f["family"] for f in fam]); ax[1, 0].set_ylabel("P(disconnected)"); ax[1, 0].legend(fontsize=7)
        ax[1, 0].set_title("E298 beyond the symmetric sector: no protection")
    else: blank(ax[1, 0], "E298 pending")
    s = D("E301_integrated.json")
    if s:
        names = list(s["cells"]); m = [s["cells"][c]["mean_E_per_N"] for c in names]; se = [s["cells"][c]["se"] for c in names]
        ax[1, 1].bar(range(len(names)), m, yerr=se, color=[C[2] if c == "G1T1C1" else C[0] for c in names])
        ax[1, 1].set_xticks(range(len(names))); ax[1, 1].set_xticklabels(names, rotation=45, fontsize=7); ax[1, 1].set_ylabel("final E_loc/N (mean ± SE, 6 seeds)")
        ax[1, 1].set_title(f"E301 factorial (integration {'T' if s['integration'] else 'F'})")
    else: blank(ax[1, 1], "E301 pending")
    if d and "hyst" in d:
        for k, h in enumerate(d["hyst"]):
            for ph, ls in (("heat", "-"), ("cool", "--")):
                rr = [r for r in h["rows"] if r["phase"] == ph]; ax[1, 2].plot([r["T"] for r in rr], [r["E_per_N"] for r in rr], ls, color=C[k], label=f"seed {k} {ph}")
        ax[1, 2].set_xlabel("T"); ax[1, 2].set_ylabel("E_loc/N"); ax[1, 2].legend(fontsize=6); ax[1, 2].set_title("E293c 8×8 torus hysteresis")
    else: blank(ax[1, 2], "E293 hysteresis pending")
    fig.tight_layout(); out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP40_geometry.png"); fig.savefig(out, dpi=130); plt.close(fig); return out


def environments():
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    g = D("E296_gr_radiation_shell.json")
    if g:
        fam = g["family"]; ax[0, 0].loglog([r["sigma"] for r in fam], [r["compact"] for r in fam], "o", ms=3, color=C[0], label="membrane equilibria 2M/R")
        st = [r for r in g["E296b_rows"] if r.get("stable")]; ax[0, 0].loglog([r["sigma"] for r in st], [r["compact"] for r in st], "x", color=C[2], label="radially stable (both methods)")
        ax[0, 0].axhline(g["box_turning_point"]["two_m_over_R"], color="k", ls=":", lw=0.8, label="rigid-box turning point 0.4926")
        ax[0, 0].axhline(0.01, color=C[1], ls="--", lw=0.8, label="H40-4 threshold 0.01")
        ax[0, 0].set_xlabel("σ (units ρ_c^½)"); ax[0, 0].set_ylabel("2M/R"); ax[0, 0].legend(fontsize=7); ax[0, 0].set_title("E296 GR radiation-supported membrane shell")
        rows = g["E296h_landscape_rv_neg"]["rows"]; ax[0, 1].semilogx([r[0] for r in rows], [r[1] for r in rows], "-", color=C[3])
        ax[0, 1].axvline(g["E296h_barrier"]["R_barrier_GR"], color="k", ls=":", lw=0.8)
        ax[0, 1].set_xlabel("R"); ax[0, 1].set_ylabel("M(R; S) at fixed entropy"); ax[0, 1].set_title("E296h ρ_v < 0: stable minimum, barrier (dotted), runaway")
    else: blank(ax[0, 0], "E296 pending"); blank(ax[0, 1], "E296 pending")
    p = D("E295_pinned_wall.json")
    if p:
        sc = [r for r in p["E295a_scan"]]; conv = [r for r in sc if r["resid"] < 1e-8]; nc = [r for r in sc if r["resid"] >= 1e-8]
        ax[0, 2].semilogx([r["kappa"] for r in conv], [r["width"] for r in conv], "o", color=C[0], label="converged")
        ax[0, 2].semilogx([r["kappa"] for r in nc], [r["width"] for r in nc], "o", mfc="none", color=C[1], label="not converged (6000 iters)")
        ax[0, 2].axhspan(11.7, 12.3, color=C[2], alpha=0.2, label="registered target 12 ± 0.3")
        ax[0, 2].set_xlabel("κ"); ax[0, 2].set_ylabel("plateau width"); ax[0, 2].legend(fontsize=7); ax[0, 2].set_title("E295a pinning: width ∝ −ln κ (fails in range)")
    else: blank(ax[0, 2], "E295 pending")
    c = D("E297_cycles.json")
    if c and "summary" in c:
        S = c["summary"]; arms = [a for a in S if not a.startswith("HM_") and a != "STATIC"]
        for k, (key, lab) in enumerate((("vs_STATIC", "cyclic − STATIC"), ("vs_HM", "cyclic − heat-matched"))):
            ax[1, 0].errorbar(np.arange(len(arms)) + 0.15 * k, [S[a][key]["mean"] for a in arms], yerr=[2 * S[a][key]["se"] for a in arms], fmt="o", color=C[k], label=lab + " (±2 SE)")
        ax[1, 0].axhline(0, color="k", lw=0.6); ax[1, 0].set_xticks(range(len(arms))); ax[1, 0].set_xticklabels(arms, fontsize=7)
        ax[1, 0].set_ylabel("paired difference in Δf (t = 30 → end)"); ax[1, 0].legend(fontsize=7)
        ax[1, 0].set_title(f"E297 (n=32 paired): E297a {c['verdict']['E297a']}, E297b {c['verdict']['E297b']}")
    else: blank(ax[1, 0], "E297 pending")
    w = D("E299_cycle_work.json")
    if w:
        for k, (am, gm) in enumerate(((1.3, 0.03), (1.9, 0.03), (1.9, 0.1))):
            rs = sorted([r for r in w["rows"] if r["amax"] == am and r["gamma"] == gm and r["k"] == 0.5], key=lambda r: r["P"])
            ax[1, 1].loglog([r["P"] for r in rs], [max(r["W_load"], 1e-12) for r in rs], "o-", ms=3, color=C[k], label=f"a_max={am}, γ={gm}, k=0.5")
        ax[1, 1].set_xlabel("cycle period P"); ax[1, 1].set_ylabel("W_load over 20 cycles"); ax[1, 1].legend(fontsize=7)
        ax[1, 1].set_title("E299 driven work to a load (source: prescribed a(t))")
    else: blank(ax[1, 1], "E299 pending")
    r = D("E300_radiative_architectures.json")
    if r:
        Ts = [300, 600, 1000, 1500]
        for k, q in enumerate(("1 GW", "1 TW", "100 TW")):
            ax[1, 2].loglog(Ts, [r["A2_orbital"]["rows"][f"{q}|{T}K"]["area_two_sided_m2"] / 1e6 for T in Ts], "o-", color=C[k], label=q)
        ax[1, 2].set_xlabel("radiator T (K)"); ax[1, 2].set_ylabel("two-sided area (km²)"); ax[1, 2].legend(fontsize=7)
        ax[1, 2].set_title("E300 orbital radiator area ∝ Q/T⁴")
    else: blank(ax[1, 2], "E300 pending")
    fig.tight_layout(); out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP40_environments.png"); fig.savefig(out, dpi=130); plt.close(fig); return out


if __name__ == "__main__":
    print(geometry()); print(environments())
