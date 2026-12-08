"""CLAUDE-DNUM CP39 figures: FIGURES/CLAUDE-DNUM-CP39_geometry.png (E283–E287) and FIGURES/CLAUDE-DNUM-CP39_walls.png (E288–E291)."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
C = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def geometry():
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    d = D("E283_torus_bounds.json")
    for k, dd in enumerate((2, 3, 4)):
        rs = [c for c in d["E283b_constructions"] if len(c["dims"]) == dd]
        ax[0, 0].loglog([c["N"] for c in rs], [c["switches"] for c in rs], "o", color=C[k], label=f"d = {dd}: constructed")
        N = np.array([c["N"] for c in rs], float); ax[0, 0].loglog(N, N**((dd - 1) / dd), "-", color=C[k], lw=0.8)
    ax[0, 0].set_xlabel("N = L^d"); ax[0, 0].set_ylabel("switches to bisect"); ax[0, 0].legend(fontsize=8, loc="lower right")
    ax[0, 0].set_title("E283 k_min = L^(d−1) (lines: N^((d−1)/d))")
    a2 = ax[0, 0].inset_axes([0.1, 0.6, 0.35, 0.32]); pr = d["E283d"]
    a2.loglog([r["N"] for r in pr if len(r["dims"]) == 2], [r["t_star"] for r in pr if len(r["dims"]) == 2], "k.-")
    a2.set_title("protection-time bound t*", fontsize=7); a2.tick_params(labelsize=6)
    q = D("E284_dynamical_fragmentation.json")
    for k, r in enumerate([r for r in q["runs"] if r["k_bfs"] is not None]):
        ax[0, 1].plot(r["P_disc_traj_t"], r["P_disc_traj"], color=C[k % 6], lw=1, label=f"{r['name']} (N={r['N']}, k={r['k_bfs']})")
        ax[0, 1].axhline(r["P_mc"], color=C[k % 6], ls=":", lw=0.8)
    ax[0, 1].set_yscale("log"); ax[0, 1].set_xlabel("t (K0 = 1)"); ax[0, 1].set_ylabel("P(disconnected)")
    ax[0, 1].set_title("E284 symmetric-sector dynamics (dotted: microcanonical)"); ax[0, 1].legend(fontsize=7)
    m = D("E285_matter_geometry.json")["E285b_raw"]; Ns = sorted({int(k.split("|")[2]) for k in m})
    for k, arm in enumerate(("NONE", "HCB-P", "HCB-pi", "FP")):
        ax[0, 2].loglog(Ns, [m[f"{arm}|0.1|{N}"]["P_conn"] for N in Ns], "o-", ms=3, color=C[k], label=f"{arm}, K0 = 0.1")
    ax[0, 2].loglog(Ns, [m[f"HCB-pi|1.0|{N}"]["P_conn"] for N in Ns], "--", color=C[2], label="HCB-π, K0 = 1")
    ax[0, 2].loglog(Ns, 0.36 * (np.array(Ns) / 72.0)**-0.5, "k:", label="∝ N^(−1/2)")
    ax[0, 2].set_xlabel("N"); ax[0, 2].set_ylabel("P_conn (ground state)"); ax[0, 2].set_title("E285 matter-coupled geometry"); ax[0, 2].legend(fontsize=7)
    L = D("E286_287_locality.json")
    if "E286a" in L:
        for k, key in enumerate(("uniform|0|0.01", "exp|5|0.01", "exp|20|0.01", "pow|1.5|0.01", "pow|2.5|0.01", "pow|3.5|0.01")):
            v = L["E286a"][key]
            ax[1, 0].loglog(v["k"], v["reg_ratio"], "o-", ms=3, color=C[k], label=key.replace("|0.01", "").replace("|0", ""))
            ax[1, 0].loglog(v["k"], np.maximum(v["ph_ratio"], 1e-4), "x--", ms=4, color=C[k], lw=0.8)
        ax[1, 0].axhline(1, color="k", lw=0.6); ax[1, 0].set_xlabel("k"); ax[1, 0].set_ylabel("Γ/ω")
        ax[1, 0].set_title("E286a p = 0.01: registered (o) vs spectral IQR, post hoc (x; floor 1e-4)", fontsize=9); ax[1, 0].legend(fontsize=7)
    sp = L["E286b"]; spans = sorted(int(s) for s in sp)
    ax[1, 1].plot(spans, [sp[str(s)]["min"] for s in spans], "o-", label="min ΔE_loc"); ax[1, 1].plot(spans, [sp[str(s)]["mean"] for s in spans], "s-", label="mean ΔE_loc")
    ax[1, 1].set_xlabel("span of created edges (torus metric, diagnostic)"); ax[1, 1].set_ylabel("ΔE_loc"); ax[1, 1].legend(fontsize=8)
    ax[1, 1].set_title("E286b intrinsic local energy is length-blind (r ≥ 6)")
    if "E287b" in L:
        for k, N in enumerate((64, 100, 144)):
            rs = [r for r in L["E287b"] if r["N"] == N]
            ax[1, 2].scatter([r["E_final"] for r in rs], [r["largest"] for r in rs], color=C[k], label=f"anneal N = {N}")
        rs = L.get("E287c", [])
        for k, T in enumerate((0.25, 0.5, 1.0)):
            x = [r["mean_d_ratio"] for r in rs if r["T"] == T]
            ax[1, 2].scatter([-1 - k] * len(x), x, marker="^", color=C[3 + k], label=f"torus at T = {T}: ⟨d⟩/⟨d⟩₀")
        ax[1, 2].set_xlabel("final E_loc  (negative x: torus persistence runs)"); ax[1, 2].set_ylabel("largest fraction / ⟨d⟩ ratio")
        ax[1, 2].set_title("E287 relational model: formation and persistence"); ax[1, 2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP39_geometry.png"), dpi=130); plt.close(fig)


def walls():
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    d = D("E288_recoil_independent.json")
    g = d["R_grid"]; om = np.array(sorted(float(k) for k in g)); R = np.array([g[str(o) if str(o) in g else repr(o)] for o in om])
    kL = np.sqrt(om**2 - 1.31717633936**2); kH = np.sqrt(om**2 - 1.50500713986**2)
    ax[0, 0].semilogy(om, np.maximum(R, 1e-8), label="R(ω), E288 profile"); ax[0, 0].semilogy(om, (kL - kH) / (kL + kH), "k--", label="R*")
    ph = D("E288_posthoc_convention.json")
    for w, c in ((11.9, C[2]), (12.1, C[3])):
        rr = [r for r in ph["rows"] if r["w"] == w]; ax[0, 0].semilogy([r["omega"] for r in rr], [max(r["R_E288solver_E275profile"], 1e-8) for r in rr], "o", ms=3, color=c, label=f"E275 profile, w = {w} (post hoc)")
    ax[0, 0].set_xlabel("ω"); ax[0, 0].set_ylabel("R"); ax[0, 0].set_title("E288a reflection: plateau-width sensitive below m_M"); ax[0, 0].legend(fontsize=7)
    for kind, mk in (("three", "o"), ("kink", "s")):
        rs = [r for r in d["runs"] if r["kind"] == kind]
        ax[0, 1].scatter([r["pred_dP_over_E"] for r in rs], [r["dP_over_E"] for r in rs], c=[r["A"] for r in rs], marker=mk, cmap="viridis", label=kind)
    x = np.linspace(-1.7, 0.2, 10); ax[0, 1].plot(x, x, "k:"); ax[0, 1].axhline(0, color="gray", lw=0.5)
    ax[0, 1].set_xlabel("linear prediction ΔP/E"); ax[0, 1].set_ylabel("measured ΔP/E"); ax[0, 1].set_title("E288b–d (colour = A; o three-vacuum, s DNUM kink)"); ax[0, 1].legend(fontsize=7)
    bl = [r for r in d["runs"] if r["kind"] == "three"]
    ax[0, 2].scatter([r["omega"] for r in bl], [r["sub_H_shift"] - r["sub_L_shift"] for r in bl], c=[r["A"] for r in bl], cmap="viridis")
    ax[0, 2].axhline(0, color="k", lw=0.5); ax[0, 2].set_xlabel("ω"); ax[0, 2].set_ylabel("Δ(plateau width)")
    ax[0, 2].set_title("E288 internal mode: sub-walls approach");
    s = D("E289_radiation_shell.json"); Rg = np.linspace(0.05, 1.3, 400); ac = s["a_c_closed_form"]
    for k, f in enumerate((0.25, 0.5, 0.9, 1.1)):
        a = f * ac; U = 4 * math.pi * Rg**2 - 4 * math.pi / 3 * 2 * Rg**3 + a / Rg; ax[1, 0].plot(Rg, U, color=C[k], label=f"a = {f} a_c")
    ax[1, 0].set_ylim(0, 25); ax[1, 0].set_xlabel("R (units 2σ/ε)"); ax[1, 0].set_ylabel("U(R)"); ax[1, 0].set_title("E289a radiation-supported bubble (flat)"); ax[1, 0].legend(fontsize=8)
    rows = s["E289c"]["rows"]; ax[1, 1].plot([r["R"] for r in rows], [r["A_over_VEV"] for r in rows], "o-", label="required A / VEV (best case)")
    ax[1, 1].axhline(0.3, color="k", ls="--", label="feasibility threshold 0.3"); ax[1, 1].set_xlabel("bubble radius R"); ax[1, 1].legend(fontsize=8)
    ax[1, 1].set_title("E289c DNUM in-band confinement: infeasible at R ≤ 100")
    if os.path.exists(os.path.join(ROOT, "DATA", "E290_291_cycles.json")):
        c = D("E290_291_cycles.json")["summary"]
        for k, P in enumerate(("0", "100", "200", "400")):
            v = c[P]; Pc = int(P) if P != "0" else 200; ends = [(j + 1) * Pc for j in range(len(v["per_cycle_df"]))]
            ax[1, 2].plot(ends, np.cumsum(v["per_cycle_df"]), "o-", color=C[k], label=f"{'STATIC' if P == '0' else 'P = ' + P}")
        ax[1, 2].set_xlabel("t − t_f"); ax[1, 2].set_ylabel("cumulative Δ light fraction"); ax[1, 2].set_title("E290 expansion–contraction cycles"); ax[1, 2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP39_walls.png"), dpi=130); plt.close(fig)


if __name__ == "__main__":
    geometry(); walls(); print("ok")
