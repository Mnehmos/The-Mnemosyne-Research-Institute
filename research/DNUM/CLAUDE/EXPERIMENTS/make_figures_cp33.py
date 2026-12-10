"""CP33 figures (all computed from DATA/*.json).
FIGURES/CLAUDE-DNUM-CP33_overview.png:
 (a) E205: heuristic Q<=1 & L<=L_P windows in M/m_P vs rho_c/rho_P (f = 1/2), with rho_min = 0.403 rho_P (CL-221 withdrawn);
 (b) E207: inner-horizon e-folds N(eps -> 0) vs evaporation exponent q (post-hoc P2): converges for q < 3, diverges q >= 3;
 (c) E208/E209: spinor sigma_max per channel/gamma; DA weighted coefficients C_w;
 (d) E214: kink count vs tau_Q under four counting rules (registered + post hoc), 8 seeds, SEM bars.
FIGURES/CLAUDE-DNUM-CP33_cosmogenesis.png: E214d vacuum fractions (asymmetric vs symmetric); E215 absorbing chain;
 E217 identifiability matrix at S4-like precision (post hoc), with the BH-origin row non-identifiable everywhere."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]; e205 = D("E205_mass_window_refinement.json")
for k, w in e205["windows"].items():
    if w["both"] and w["both"].get("M_over_mP"):
        lo, hi = w["both"]["M_over_mP"]; a.plot([float(k)] * 2, [lo, hi], c="#1f77b4", lw=4, solid_capstyle="butt")
a.axvline(e205["rho_min"]["rho_min_over_rhoP"], c="#d62728", ls=":", label="rho_min = 0.403 rho_P (window closes at M = m_P/f)")
p = e205["principal_point"]; a.plot(p["rho_over_rhoP"], p["M_over_mP"], "k*", ms=10, label="principal point (0.41 rho_P, mu = 2.37)")
a.axhline(2, c="gray", lw=0.7, ls="--", label="M = m_P/f = 2 m_P")
a.set_xlabel("rho_c / rho_P"); a.set_ylabel("M / m_P (heuristic window)"); a.legend(fontsize=6.5)
a.set_title("(a) E205: continuous heuristic windows exist below rho_P -> CL-221 withdrawn\n(Q is a heuristic index; NOT physical feasibility)", fontsize=8)

a = ax[0, 1]; P2 = D("E207_evaporation_asymptotics.json")["posthoc"]["P2_convergence_in_eps"]
q = [float(k) for k in P2]; n10 = [P2[k]["N_1e10"] for k in P2]; n14 = [P2[k]["N_1e14"] for k in P2]
a.semilogy(q, n10, "o-", label="N at eps = 1e-10"); a.semilogy(q, n14, "s-", label="N at eps = 1e-14")
a.axvline(3, c="#d62728", ls=":", label="q = 3: divergence threshold"); a.axvspan(4, 8.2, color="#ff7f0e", alpha=0.12, label="all 4-D greybody laws (q >= 4)")
a.set_xlabel("evaporation exponent q (d eps/dt ∝ -eps^{q/2})"); a.set_ylabel("inner-horizon e-folds N"); a.legend(fontsize=6.5)
a.set_title("(b) E207: blueshift converges iff q < 3; physical laws have q >= 4", fontsize=8)

a = ax[1, 0]; e208 = D("E208_spinor_bounce_survival.json")["E208a_rows"]; e209 = D("E209_lqc_perturbation_schemes.json")["E209a"]
lab = [f"{r['channel']}\ngamma={r['gamma']:.3g}" for r in e208]; a.bar(range(len(e208)), [r["sigma_max"] for r in e208], color="#2ca02c")
a.set_xticks(range(len(e208))); a.set_xticklabels(lab, fontsize=7); a.set_ylabel("E208 sigma_max (finite; not a stability claim)")
t = a.twinx(); ks = ["dust", "radiation", "stiff"]; t.plot(np.arange(len(ks)) + 0.0, [e209[k]["C"] for k in ks], "kD--", label="E209 C_w: dust / rad / stiff")
t.set_ylabel("DA weighted coefficient C_w"); t.legend(fontsize=6.5, loc="upper right")
a.set_title("(c) E208 spinor amplification through the bounce; E209 C_w = 1.3398 / 1.3599 / 1.3806 reproduced", fontsize=8)

a = ax[1, 1]; s = D("E214_vacuum_ecology.json")["summary"]; ph = D("E214_posthoc.json")["summary"]
tq = [x["tau_Q"] for x in s]
a.errorbar(tq, [x["k30_mean"] for x in s], [x["k30_sem"] for x in s], fmt="o-", label="registered: t_form(v^2/2) + 30 [defective]")
a.errorbar(tq, [x["kE199_mean"] for x in s], [x["kE199_sem"] for x in s], fmt="s-", label="E199 rule: t_c + 4 tau_Q + 60")
tp = [x["tau_Q"] for x in ph]
a.errorbar(tp, [x["k_tf30"][0] for x in ph], [x["k_tf30"][1] for x in ph], fmt="^--", label="post hoc P1: t_f' + 30 (exp 0.13, F)")
a.errorbar(tp, [x["k_2tf"][0] for x in ph], [x["k_2tf"][1] for x in ph], fmt="v--", label="post hoc P2: t_c + 2(t_f' - t_c) (exp 0.30, T)")
tt = np.array([64, 512.]); a.loglog(tt, 46 * (tt / 64)**(-1 / 3), "k:", lw=0.8, label="tau_Q^{-1/3}")
a.set_xscale("log"); a.set_yscale("log"); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xticks([16, 32, 64, 128, 256, 512]); a.set_xticklabels(["16", "32", "64", "128", "256", "512"]); a.set_xlabel("tau_Q"); a.set_ylabel("kinks (L = 2000)"); a.legend(fontsize=6)
a.set_title("(d) E214: the exponent depends on the counting time; KZ-proportional counting gives ~0.30", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP33_overview.png"), dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1, 1, 1.6]))
a = ax[0]; d = D("E214_vacuum_ecology.json")["E214d"]
for i, (k, c) in enumerate((("asym", "#d62728"), ("sym", "#1f77b4"))):
    m = [d[f"{k}_frac_30"][0], d[f"{k}_frac_400"][0]]; e = [d[f"{k}_frac_30"][1], d[f"{k}_frac_400"][1]]
    a.errorbar([30 + 8 * i, 400 + 8 * i], m, e, fmt="o-", c=c, label=("eta = 0.3 (heavier vacuum s > 0)" if k == "asym" else "symmetric control"))
a.axhline(0.5, c="gray", lw=0.6); a.set_xlabel("t - t_form"); a.set_ylabel("fraction in s > 0"); a.legend(fontsize=7)
a.set_title("E214d: degenerate but inequivalent vacua — the lighter-mass\nvacuum wins (no energy bias; no geometry evolved)", fontsize=8)
a = ax[1]; e215 = D("E215_cosmological_fertility.json"); P = np.array(e215["markov"]["P"])
im = a.imshow(np.log10(np.maximum(P, 1e-45)), cmap="viridis"); plt.colorbar(im, ax=a, fraction=0.046, label="log10 P(i -> j)")
a.set_xticks(range(4)); a.set_yticks(range(4)); a.set_xticklabels(["V1", "V2", "V3=0", "V4<0"]); a.set_yticklabels(["V1", "V2", "V3=0", "V4<0"])
a.set_title("E215: embedded chain — V3 (Minkowski) and V4 (AdS) absorbing,\nsterile; absorption with probability 1", fontsize=8)
a = ax[2]; ph = D("E217_posthoc.json"); names = list(D("E217_origin_identifiability.json")["mechanisms"])
n = len(names); Mx = np.full((n, n), np.nan)
for i in range(n):
    for j in range(n):
        if i == j: continue
        key = f"{names[min(i,j)]} | {names[max(i,j)]}"; Mx[i, j] = 1.0 if ph["identifiability_S4"][key]["identifiable"] else 0.0
a.imshow(Mx, cmap="RdYlGn", vmin=0, vmax=1)
short = ["SR large-field", "SR small-field", "LQC + infl.", "open CDL", "matter bounce", "ekpyrotic", "string gas", "BH origin"]
a.set_xticks(range(n)); a.set_yticks(range(n)); a.set_xticklabels(short, rotation=45, ha="right", fontsize=7); a.set_yticklabels(short, fontsize=7)
a.set_title("E217 (post hoc): identifiable at CMB-S4-like precision (green) vs not (red);\nRECALLED prediction ranges; BH origin has no derived mapping -> untested", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP33_cosmogenesis.png"), dpi=150); plt.close(fig)
print("ok")
