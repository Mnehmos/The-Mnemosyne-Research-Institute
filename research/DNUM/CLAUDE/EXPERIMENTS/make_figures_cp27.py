"""CP27 overview: (a) E145 overtaking does not stop mass inflation, (b) E147/E148 transient regions: ln q vs budget B,
(c) E144 remainder bound, (d) E151 semiclassical budget vs required budget."""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e144, e145, e147, e151 = D("E144_mellin_proof.json"), D("E145_qos_contradiction.json"), D("E147_149_transient_regions.json"), D("E150_151_ignition_timescales.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))

a = ax[0, 0]
sty = {("A", "II"): ("#d62728", "-", "A, start f<0 (CP26 placement)"), ("A", "III"): ("#d62728", ":", "A, start f>0 (static core)"),
       ("B", "II"): ("#1f77b4", "-", "B, start f<0"), ("RN", "II"): ("k", "--", "RN control")}
for r in e145["runs"]:
    key = (r["kind"], r["side"])
    if r["p"] != 0 or key not in sty: continue
    c, ls, lab = sty[key]
    a.plot([x["kappa_minus_dv"] for x in r["rows"]], [x["ln_abs_f2"] for x in r["rows"]], ls, c=c, label=lab)
    if r["overtaken_at_v"] and r["kind"] == "A":
        t = r["kappa_minus"] * (r["overtaken_at_v"] - 1)
        a.axvline(t, c=c, lw=0.6); a.text(t + 0.7, 14, "r₋ overtakes shell\n(CP26 stopped here)", fontsize=7, color=c)
a.set_xlabel("κ₋ (v − v₀)"); a.set_ylabel("ln |f₂| behind the outgoing shell"); a.legend(fontsize=7, loc="upper left")
a.set_title("(a) E145: after overtaking, variant A inflates at rate κ₋\n(steady influx; ln q obeys d ln q/dv = −∂ᵣf/2)", fontsize=8)

b = ax[0, 1]
o = e147["runs"]["ordinary"]; ex = e147["runs"]["inner_extremal"]
po = e147["posthoc_plateau"]["ordinary"]; pe = e147["posthoc_plateau"]["inner_extremal"]
b.plot([x["V"] for x in o], [x["max_lnq"] for x in o], "o-", c="#d62728", label="ordinary: max ln q")
b.plot([x["V"] for x in o], [x["B"] for x in o], "x--", c="#d62728", label="ordinary: B = ∫κ₋dv")
b.plot([x["V"] for x in ex], [x["max_lnq"] for x in ex], "s-", c="#2ca02c", label="inner-extremal, moving horizon")
b.plot([x["V"] for x in pe], [x["max_lnq"] for x in pe], "^-", c="#9467bd", label="inner-extremal, static plateau")
b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel("trapped-region lifetime V (toy units)"); b.set_ylabel("ln(blueshift factor)")
b.legend(fontsize=7); b.set_title("(b) E147/E148: e^B is the right exponent for ordinary inner horizons;\nextremal: power law if static, faster if moving", fontsize=8)

c = ax[1, 0]
rem = e144["M5"]["remainder_b008"]
c.semilogy([x["K"] for x in rem], [x["actual"] for x in rem], "o-", label="actual truncation error")
c.semilogy([x["K"] for x in rem], [x["bound"] for x in rem], "s--", label="bound |t_K| z/(1−z)")
c.set_xlabel("terms kept per branch, K"); c.set_ylabel("|T̂ − partial sum| at b = 0.08"); c.legend(fontsize=7)
c.set_title("(c) E144: Mellin–Barnes proof complete; remainder bound holds\n(M(s) = 2√πΓ(s)Γ(3s+3/2)/Γ(4s+2) verified to 1e-17)", fontsize=8)

d = ax[1, 1]
rows = e151["E151"]; lab = ["%g M☉\n%s" % (r["M_msun"], "toy ρc" if r["rho_c"] < 1e80 else "Planck ρc") for r in rows]
xx = np.arange(len(rows))
d.bar(xx - 0.2, [math.log10(r["B_max"]) for r in rows], 0.4, label="allowed: log₁₀ B_max (2-D Polyakov ≤ ρc)")
d.bar(xx + 0.2, [math.log10(r["B_if_region_lasts_one_light_time"]) for r in rows], 0.4, label="needed if region lasts GM/c³")
d.plot(xx, [r["log10_B_if_removed_by_Hawking"] for r in rows], "k_", ms=18, mew=2, label="needed if removed by Hawking evaporation")
d.set_xticks(xx); d.set_xticklabels(lab, fontsize=6); d.set_ylabel("log₁₀ B"); d.set_ylim(0, 200); d.legend(fontsize=6, loc="upper left", framealpha=0.95)
d.set_title("(d) E151: survival budget vs required budget\n(ordinary inner horizon of the DNUM exterior)", fontsize=8)
fig.tight_layout()
out = os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP27_overview.png")
fig.savefig(out, dpi=150); print(out)
