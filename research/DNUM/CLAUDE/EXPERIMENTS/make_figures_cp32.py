"""CP32 figures (all computed from DATA/*.json or re-evaluated closed forms).
FIGURES/CLAUDE-DNUM-CP32_overview.png:
 (a) E193: the identity (L/L_P) Q = f^2 (M/m_P)^2 on every E186 atlas point; the E187 floor M >= 10 m_P vs the allowed M <= m_P/f;
 (b) E194/E195: exact kappa_± M and the s-wave budget B vs mu - 1 (rho_c = rho_P and 1e-20 rho_P);
 (c) E196: near-extremal evaporation mu - 1 vs t and the inner-horizon e-fold count;
 (d) E197: max growth rate vs x for the scalar and chiral 1+1 channels, with the bounce-integrated ln A vs gamma.
FIGURES/CLAUDE-DNUM-CP32_transitions.png: E199 kinks vs tau_Q (5 seeds), kinks vs front speed V (tau_Q = 8, 32); E202 total
 mass vs lifetime for Type II–IV Hawking populations."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")
e186, x = D("E186_187_mass_atlas.json"), D("E193_196_exact_extremality.json")
e197 = D("E197_spinor_amplification.json")

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]
M = np.array([p["M_over_mP"] for p in e186["atlas"]]); prod = np.array([p["L_req_over_LP"] * p["Q_QI"] for p in e186["atlas"]])
a.loglog(M, prod, ".", ms=4, c="#1f77b4", label="(L_req/L_P) x Q on the 245 E186 atlas points")
mm = np.geomspace(M.min(), M.max(), 50); a.loglog(mm, 0.25 * mm**2, "k--", lw=0.8, label="f^2 (M/m_P)^2, f = 0.5")
a.axhline(1, c="#d62728", lw=0.8); a.axvline(2, c="#d62728", ls=":", label="both criteria => M <= m_P/f = 2 m_P")
a.axvline(10, c="#9467bd", ls=":", label="E187 floor M >= 10 m_P")
a.set_xlabel("M / m_P"); a.set_ylabel("(L_req/L_P) Q"); a.legend(fontsize=6.5)
a.set_title("(a) E193: the E187 'exclusion' is an identity: L <= L_P and Q <= 1 together force M <= m_P/f,\n"
            "incompatible with the M >= 10 m_P floor (principal's correction confirmed)", fontsize=8)

b = ax[0, 1]
G = x["E194_geometry"]; mu1 = np.array([g["mu"] - 1 for g in G]); ok = mu1 > 0
b.loglog(mu1[ok], [g["kM_minus"] for g, o in zip(G, ok) if o], "o-", c="#d62728", ms=3, label="kappa_- M (exact)")
b.loglog(mu1[ok], [g["kM_plus"] for g, o in zip(G, ok) if o], "s-", c="#1f77b4", ms=3, label="kappa_+ M (exact)")
b.loglog(mu1[ok], 3 / (27 / (32 * (1 + mu1[ok])**2))**(2 / 3), "k:", lw=0.8, label="CP31 approximation 3M/r_-^2")
b2 = b.twinx()
for rc, col in ((1.0, "#2ca02c"), (1e-20, "#9467bd")):
    A = [r for r in x["E195_atlas"] if abs(r["rho_over_rhoP"] - rc) / rc < 1e-6]
    b2.semilogx([r["mu"] - 1 for r in A], [r["B_exact"] for r in A], "^--", c=col, ms=3, label=f"budget B, rho_c = {rc:g} rho_P")
b2.set_ylabel("s-wave budget B (e-folds)"); b2.legend(fontsize=6, loc="lower right")
b.set_xlabel("mu - 1 = M/M_ext - 1"); b.set_ylabel("surface gravity x M"); b.legend(fontsize=6, loc="upper left")
b.set_title("(b) E194/E195: exact quartic geometry; M_ext = sqrt(8/(9 pi rho_c)) (x3.079 vs CP31);\n"
            "kappa_± ∝ (mu-1)^{1/2}; B grows near extremality (no stability claim from kappa -> 0)", fontsize=8)

c = ax[1, 0]
for ev in x["E196_evaporation"]:
    if ev["rho_over_rhoP"] == 1e-20:
        t = np.array(ev["t_s"][1:]); c.loglog(t, ev["eps"][1:], label=f"mu - 1 ({ev['law']} luminosity), rho_c = 1e-20 rho_P")
        c.loglog(t, ev["N_efolds"][1:], "--", label=f"inner-horizon e-folds ∫kappa_- dt ({ev['law']})")
c.set_xlabel("time since mu = 2 (s)"); c.legend(fontsize=6.5)
c.set_title("(c) E196: evaporation approaches extremality only as mu - 1 ∝ 1/t (never reached); the inner-horizon\n"
            "e-fold count grows ∝ t^{1/2} >> B: evaporation does not outrun the instability", fontsize=8)

d = ax[1, 1]
for ch, col in (("scalar", "#1f77b4"), ("chiral", "#d62728")):
    T = e197["Gamma_max_vs_x"][ch]
    d.plot([r["x"] for r in T], [r["Gmax"] for r in T], c=col, label=f"max growth rate / m, {ch} channel (1+1)" + (" (UV-flat m sqrt(x-1) for x > 1)" if ch == "scalar" else ""))
d.axvline(1, c="k", ls=":", lw=0.7); d.axvline(2, c="k", ls="--", lw=0.7)
d.set_xlabel("x = g n / m  (enthalpy zero at 1, bounce at 2)"); d.set_ylabel("Gamma_max / m")
ins = d.inset_axes([0.08, 0.55, 0.35, 0.35])
for ch, col in (("scalar", "#1f77b4"), ("chiral", "#d62728")):
    A = [r for r in e197["E197d_amplification"] if r["channel"] == ch]
    ins.loglog([r["gamma"] for r in A], [r["lnA_max"] for r in A], "o-", c=col, ms=3)
ins.axvspan(8 / 9, 16 / 3, color="0.85"); ins.set_xlabel("gamma = 8 pi G/(3g)", fontsize=6); ins.set_ylabel("ln A_max", fontsize=6)
ins.tick_params(labelsize=6); ins.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
d.legend(fontsize=6.5, loc="lower right")
d.set_title("(d) E197: finite rates; integrated through a bounce (proxy) ln A ∝ gamma^{-1/2} = 0.5–2.7 in the\n"
            "EC range (grey) — finite amplification, not destruction, if seeds are small", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP32_overview.png"), dpi=150); plt.close(fig)

e199, e202 = D("E199_gravitating_vacuum_transitions.json"), D("E201_203_hawking_civilizations.json")
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
A = e199["A"]
ax[0].errorbar([r["tau_Q"] for r in A], [r["mean"] for r in A], yerr=[r["sem"] for r in A], fmt="o-", c="#1f77b4")
tq = np.array([16, 128]); ax[0].plot(tq, A[2]["mean"] * (tq / 16)**(-1 / 3), "k:", lw=0.8, label="slope -1/3 (mean field)")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xticks([4, 8, 16, 32, 64, 128]); ax[0].set_xticklabels(["4", "8", "16", "32", "64", "128"])
ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[0].set_xlabel("tau_Q"); ax[0].set_ylabel("kinks in L = 2000 (mean ± sem, 5 seeds)"); ax[0].legend(fontsize=7)
ax[0].set_title(f"E199a: fitted exponent on [16,128] = {e199['A_fit_exponent_16_128']:.2f}\n(registered window [0.20, 0.45]: FAILED, kept)", fontsize=8)
for r, col in zip(e199["C_critical_speed"], ("#1f77b4", "#d62728")):
    Vs = [float(k) for k in r["by_V"]]; h = np.mean(r["homogeneous"])
    ax[1].semilogx(Vs, [np.mean(r["by_V"][k]) / h for k in r["by_V"]], "o-", c=col, label=f"tau_Q = {r['tau_Q']}")
ax[1].axvline(1, c="0.5", ls=":"); ax[1].axhline(1, c="k", lw=0.6); ax[1].set_xticks([0.5, 0.8, 1.25, 2, 4]); ax[1].set_xticklabels(["0.5", "0.8", "1.25", "2", "4"]); ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].set_xlabel("front speed V (c = 1)"); ax[1].set_ylabel("kinks / homogeneous"); ax[1].legend(fontsize=7)
ax[1].set_title("E199c: critical front speed ~ c for both tau_Q\n(relativistic z = 1 Kibble–Zurek expectation)", fontsize=8)
for t, col in (("II", "#2ca02c"), ("III", "#1f77b4"), ("IV", "#d62728")):
    R = [r for r in e202["E202_table"] if abs(r["P_W"] - {"II": 3.8e26, "III": 4e37, "IV": 1e46}[t]) / r["P_W"] < 1e-6]
    ax[2].loglog([r["tau_yr"] for r in R], [r["M_tot_Msun"] for r in R], "o-", c=col, label=f"Type {t}: M_tot = 3 P tau / c^2")
ax[2].plot([2665], [56.45], "k*", ms=9, label="principal: 1e9 kg holes, Type III")
ax[2].set_xlabel("individual lifetime tau (yr)"); ax[2].set_ylabel("total hole mass (Msun)"); ax[2].legend(fontsize=6.5)
ax[2].set_title("E202: equal-mass Hawking populations (idealised; construction,\ncollection and feeding not established)", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP32_transitions.png"), dpi=150)
print("ok")
