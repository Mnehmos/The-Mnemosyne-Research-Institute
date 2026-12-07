"""CP31 figures (all CALCULATED from DATA/*.json or re-evaluated closed forms; nothing drawn by hand).
FIGURES/CLAUDE-DNUM-CP31_overview.png:
 (a) E181: c_s^2 of the tied-spin dust eps = A n - alpha n^2 across its enthalpy zero (c_s^2 -> -inf from the ordinary side);
 (b) E184: total conformal time after the bounce for each post-inflation history vs the boundaries chi_b;
 (c) E182: linear growth rate vs k for the 1+1 self-interacting spinor (field) and its averaged fluid (k sqrt(-c_s^2));
 (d) E186/E187: M_*/M_ext (L_req = L_P) and M_QI/M_ext (heuristic quantum inequality) vs rho_c/rho_P.
FIGURES/CLAUDE-DNUM-CP31_transitions.png: E188 kink counts vs tau_Q and vs phase speed V; E185 beta_o(R) per branch."""
import json, os, sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")
e184, e182, e186 = D("E184_full_history_inheritance.json"), D("E182_183_einstein_cartan_dirac.json"), D("E186_187_mass_atlas.json")

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]
A, al = 1.0, 0.3; n = np.linspace(0.05, 3.3, 4000); ep = A - 2 * al * n; cs2 = n * (-2 * al) / ep
a.plot(n[ep > 0], cs2[ep > 0], c="#1f77b4", label="enthalpy n eps' > 0 (ordinary side)")
a.plot(n[ep < 0], cs2[ep < 0], c="#d62728", label="enthalpy < 0 (NEC-violating side)")
a.axvline(A / (2 * al), c="k", ls=":", lw=0.8); a.axhspan(0, 1, color="#2ca02c", alpha=0.15, label="0 <= c_s^2 <= 1")
a.set_ylim(-20, 20); a.set_xlabel("n (units of n0)"); a.set_ylabel("c_s^2 = n eps''/eps'"); a.legend(fontsize=6.5)
a.set_title("(a) E181 / H+: eps' = eps'(n0) exp(int c_s^2 dln n); the enthalpy sign can flip\nonly where c_s^2 -> -inf (tied spin dust shown)", fontsize=8)

b = ax[0, 1]
H = e184["histories"]
labs = [h["label"].split(":")[0] for h in H]
vals = [min(h["eta_after_bounce_total"], 12) for h in H]
cols = ["#d62728" if "de Sitter" in h["label"] else ("#9467bd" if h.get("Omega_k_at_Lambda_onset") else "#1f77b4") for h in H]
b.bar(range(len(H)), vals, color=cols)
for cb in (0.05, 0.3, 0.8, 1.3):
    b.axhline(cb, c="k", ls=":", lw=0.7); b.text(len(H) - 0.4, cb, f"chi_b={cb}", fontsize=6, va="bottom", ha="right")
b.set_xticks(range(len(H))); b.set_xticklabels(labs, fontsize=7); b.set_yscale("log"); b.set_ylabel("total conformal time after bounce (closed chi units)")
b.text(1.45, 10.5, "<- B: flat radiation = infinite (clipped)", fontsize=6.5)
b.set_title("(b) E184: E176's tail 1/(aH) (A) assumed eternal inflation; decelerating exits reconnect\nevery chi_b (C, D, H); late Lambda leaves a finite event horizon (E, F, I)", fontsize=8)

c = ax[1, 0]
from E182_183_einstein_cartan_dirac import toy_growth
ks = np.geomspace(1e-3, 30, 600)
for ratio, col in ((0.2, "#1f77b4"), (0.5, "#d62728")):
    a_ = math.sqrt(ratio); r = toy_growth(1.0, 1.0, a_, ks)
    cs2_ = -ratio / (1 - ratio)
    c.loglog(ks, np.maximum(r, 1e-8), c=col, label=f"field, g n/m = {ratio}")
    c.loglog(ks, ks * math.sqrt(-cs2_), c=col, ls="--", lw=0.8, label=f"averaged fluid, c_s^2 = {cs2_:.2f}")
c.set_ylim(1e-4, 50); c.set_xlabel("k / m"); c.set_ylabel("linear growth rate / m"); c.legend(fontsize=6.5)
c.set_title("(c) E182 (1+1 toy, flat): the fluid is the k->0 limit; the spinor field is well posed\n(no UV growth) but the bounce sign keeps a finite-rate Compton-scale instability", fontsize=8)

d = ax[1, 1]
W = e186["windows"]
x = [w["rho_over_rhoP"] for w in W]
d.loglog(x, [w["Mstar_over_Mext"] for w in W], "o-", c="#2ca02c", label="M_* / M_ext  (L_req = L_P; conjectural bound)")
d.loglog(x, [w["MQI_over_Mext"] for w in W], "s-", c="#d62728", label="M_QI / M_ext  (heuristic quantum inequality)")
d.axhline(1, c="k", ls="--", lw=0.8)
d.set_xlabel("rho_c / rho_P"); d.set_ylabel("mass ratio"); d.legend(fontsize=6.5)
d.set_title("(d) E186/E187: a window M_ext < M < M_* exists only if L <= L_P is the sole limit;\nthe QI criterion closes it at every rho_c (applied outside its derived domain)", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP31_overview.png"), dpi=150); plt.close(fig)

e188, e185 = D("E188_vacuum_transitions.json"), D("E185_parent_shell_dynamics.json")
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
ph = e188["posthoc_B"]
ax[0].errorbar([r["tau_Q"] for r in ph], [r["mean"] for r in ph], yerr=[np.std(r["kinks"]) for r in ph], fmt="o-", c="#1f77b4")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xticks([2, 4, 8, 16, 32]); ax[0].set_xticklabels(["2", "4", "8", "16", "32"]); ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[0].set_xlabel("quench time tau_Q"); ax[0].set_ylabel("kinks in L = 2000 (mean of 3)")
ax[0].set_title(f"E188 (post hoc, capped n): homogeneous quench\nfitted exponent {e188['posthoc_fit_exponent']:.2f} (mean-field 1/3 or 1/4)", fontsize=8)
pd = e188["posthoc_B_distributed"]
h8 = [r["mean"] for r in ph if r["tau_Q"] == 8][0]
ax[1].semilogx([r["V"] for r in pd], [r["mean"] for r in pd], "o-", c="#9467bd", label="distributed, tau_Q = 8")
ax[1].axhline(h8, c="k", ls="--", lw=0.8, label="homogeneous, tau_Q = 8"); ax[1].axvline(1, c="0.5", ls=":")
ax[1].set_xlabel("phase speed V of the transition locus"); ax[1].set_ylabel("kinks"); ax[1].legend(fontsize=7)
ax[1].set_title("E188: density-triggered re-entry into the broken phase:\nsubluminal loci suppress domain walls", fontsize=8)
Rg = np.geomspace(1e-2, 1e3, 400)
for r in e185["table"]:
    if r["k"] == 0.5 and "dM_used" in r:
        bo = (2 * r["dM_used"] + (r["H_o"]**2 - 1 - 0.25) * Rg**3) / (2 * 0.5 * Rg**2)
        ax[2].plot(Rg, np.sign(bo) * np.log10(1 + np.abs(bo)), label=f"H_o = {r['H_o']}")
ax[2].axhline(0, c="k", lw=0.6); ax[2].set_xscale("log"); ax[2].set_xlabel("shell radius R (H_i = 1, k = 0.5)")
ax[2].set_ylabel("sign(beta_o) log10(1+|beta_o|)"); ax[2].legend(fontsize=6)
ax[2].set_title("E185: barrier-free shells (dM = 1.2 M_cr): beta_o < 0 at large R unless\nH_o^2 > H_i^2 + k^2 (then a vacuum-decay-type bubble, not a child)", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP31_transitions.png"), dpi=150)
print("ok")
