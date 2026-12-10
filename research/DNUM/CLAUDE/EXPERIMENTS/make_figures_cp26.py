"""CP26 overview: (a) E127b exact series vs principal's table, (b) E128b DTR inner-horizon dichotomy, (c) E130 Floquet bands,
(d) E137 breakdown timescale."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
b127, b128, b130, b137 = D("E127b_period_series.json"), D("E128b_inner_horizon.json"), D("E130_floquet.json"), D("E137_survival_number.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))

a = ax[0, 0]; C = float(mp.mpf(b127["C_principal"]))
cols = {"N1_natural(eps=b,T0=pi*A)": "#1f77b4", "Pa(eps=b,T0=pi*a_max)": "#2ca02c", "E127(eps=rho_rest/rho_c,T0=pi*sqrt(R0^3/2M))": "#d62728"}
lab = {"N1_natural(eps=b,T0=pi*A)": "natural (ε = B/A⁴, T0 = πA)", "Pa(eps=b,T0=pi*a_max)": "T0 = π a_max",
       "E127(eps=rho_rest/rho_c,T0=pi*sqrt(R0^3/2M))": "physical (CP25 E127)"}
for name, rows in b127["principal_table_by_convention"].items():
    if name not in cols: continue
    e = [10.0**-r["e"] for r in rows]; ce = [float(r["C_eff"]) for r in rows]
    a.semilogx(e, np.array(ce) - C, "o-", c=cols[name], ms=4, label=lab[name])
pt = {6: 0.912528374852123, 9: 0.855016366905292, 12: 0.834480329673369, 18: 0.825599871239318, 24: 0.824701066654999, 30: 0.824611078609156}
a.semilogx([10.0**-k for k in pt], np.array(list(pt.values())) - C, "kx", ms=9, label="principal's table (PRS12)")
a.axhline(0, c="k", lw=0.8); a.set_yscale("symlog", linthresh=1e-6); a.set_xlabel("ε"); a.set_ylabel("C_eff − B(−5/6,−1/2)/(3π)")
a.legend(fontsize=7); a.set_title("(a) E127b: C confirmed exactly (series = quadrature to 1e-70);\nthe O(ε) term is a convention", fontsize=8)

b = ax[0, 1]
for r in b128["runs"]:
    if r["p"] != 12: continue
    rows = [x for x in r["rows"] if "event" not in x]
    kv = [x["kappa_minus_v"] for x in rows]; f2 = [abs(float(mp.mpf(x["f2"]))) for x in rows]
    c = {"RN": "#7f7f7f", "A": "#2ca02c", "B": "#d62728"}[r["kind"]]
    l = {"RN": "RN control (mass inflation)", "A": "effective, β ∝ m², influx via m: |f₂| → 0",
         "B": "effective, β fixed (effective-NEC influx): inflation"}[r["kind"]]
    b.semilogy(kv, f2, "o-", c=c, ms=3, label=l)
b.set_xlabel("κ₋ (v − v₀)"); b.set_ylabel("|f₂| behind the outgoing shell (DTR)"); b.legend(fontsize=7)
b.set_title("(b) E128b: sign of ∂ₘf(r₋) decides DTR mass inflation\n(physical exterior: r₋∂ₘf = +2.0 → variant A)", fontsize=8)

c = ax[1, 0]
for (bb, v), col in zip(b130["scan"].items(), ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")):
    n = [r["n"] for r in v["rows"]]; tr = [abs(r["trace"]) / 2 for r in v["rows"]]
    c.plot(n, tr, ".-", c=col, ms=3, lw=0.8, label=f"ε = {bb}: unstable n = {v['unstable_n']}")
c.axhline(1, c="k", ls="--", lw=0.8); c.set_xlim(0, 45); c.set_ylim(0, 1.3)
c.set_xlabel("S³ mode number n"); c.set_ylabel("|tr M|/2  (> 1: parametric resonance)"); c.legend(fontsize=7)
c.set_title("(c) E130: narrow isolated resonance bands (test scalar); det M = 1 ± 2e-10", fontsize=8)

d = ax[1, 1]; T = b137["T3_timescales"]
lbl = [f"{r['M_msun']:.0e} M☉\nρc {r['rho_c']:.0e}" for r in T]
d.barh(range(len(T)), [np.log10(r["parent_time_to_1e20_amplification_s"]) for r in T], color="#9467bd")
d.set_yticks(range(len(T))); d.set_yticklabels(lbl, fontsize=6); d.set_xlabel("log₁₀ parent time (s) to 10²⁰ energy amplification")
d.set_title("(d) E137: threshold T3 crossed at the first v = ∞ crossing\n⇒ N_survive = 0 (pre-registered); variant A passes T1 only", fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP26_overview.png"), dpi=150); print("ok")
