"""CP10 figure: (a) E36-E bound-unstable dilation; (b) E38 capture vs camouflage ceilings; (c) E40 waste-heat capture vs
background heating; (d) E43 posterior vs prior for log P and log T_w."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e36, e38, e40, e43 = D("E36_active_client.json"), D("E38_concealment_environments.json"), D("E40_kerr_radiators_returning.json"), D("E43_fermi_multidim.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
# (a)
a0 = ax[0, 0]
for k, col in zip(["a=0.9", "a=0.998", "a=0.9999"], ["C0", "C3", "C2"]):
    rows = e36["E_free_dilation_beyond_isco"][k]["rows"]
    Dv = [r["D"] for r in rows]; Em = [r["E_minus_1"] for r in rows]; ef = [r["efold_coord_s_SgrA"] / 60 for r in rows]
    a0.plot(Dv, Em, "-o", ms=3, color=col, label=f"{k} (instability e-fold ≥ {min(ef):.0f} min at Sgr A*)")
    a0.axvline(e36["E_free_dilation_beyond_isco"][k]["D_isco"], color=col, ls=":", lw=0.8)
a0.axhline(0, color="k", lw=0.6); a0.set_xscale("log"); a0.set_xlabel("clock ratio D (prograde circular orbit)")
a0.set_ylabel("specific energy E − 1 (negative: placement releases energy)")
a0.set_title("(a) bound but unstable orbits beyond the ISCO (dotted)", fontsize=9); a0.legend(fontsize=7)
# (b)
b0 = ax[0, 1]; names = list(e38["A_environments"].keys()); short = ["quiet", "RIAF", "Seyfert", "dusty", "super-Edd", "jet"]
cap = [e38["A_environments"][n]["capture_ceiling_W_T300"] for n in names]
cap3 = [e38["A_environments"][n]["capture_ceiling_W_T3000"] for n in names]
cam = [e38["A_environments"][n]["camouflage_ceiling_W"] for n in names]
x = np.arange(len(names))
b0.bar(x - 0.27, np.log10(cap), 0.27, label="capture ceiling, 300 K")
b0.bar(x, np.log10(cap3), 0.27, label="capture ceiling, 3000 K")
b0.bar(x + 0.27, np.log10(cam), 0.27, label="camouflage ceiling (3σ of band)")
b0.set_xticks(x); b0.set_xticklabels(short, fontsize=8); b0.set_ylabel("log10 hidden power [W]"); b0.set_ylim(20, 40)
b0.set_title("(b) physical capture vs astrophysical camouflage", fontsize=9); b0.legend(fontsize=7)
# (c)
c0 = ax[1, 0]; mk = {"prograde": "o", "retrograde": "s", "zamo": "^", "static": "x"}
for a, col in [("0.0", "C0"), ("0.9", "C1"), ("0.998", "C3")]:
    for kind, m in mk.items():
        pts = [(v["killing_captured"], v["background_absorbed_rel_far"]) for k, v in e40["A_radiators"].items()
               if k.startswith(f"a={a}|") and k.endswith(kind) and v["killing_captured"] > 0]
        if pts:
            p = np.array(pts); c0.scatter(p[:, 0], p[:, 1], marker=m, color=col, s=18,
                                          label=f"a={a} {kind}" if kind in ("prograde", "static") else None)
c0.set_yscale("log"); c0.set_xlabel("fraction of waste heat (Killing energy) captured by the hole")
c0.set_ylabel("isotropic background absorbed / far value")
c0.set_title("(c) Kerr radiators: capture comes with background heating", fontsize=9); c0.legend(fontsize=6, ncol=2)
# (d)
d0 = ax[1, 1]
base = e43["baseline"]["params"]
for k, col, lab in [("logP", "C0", "log10 P (local power) [15, 37]"), ("logTw", "C3", "log10 T_w [1.48, 3.48]"),
                    ("c_cap", "C2", "capture fraction [0, 0.5]"), ("f_camo", "C1", "camouflage fraction [0, 0.3]")]:
    rng = e43["ranges"]["baseline"][k]
    q = [base[k][f"post_q{p}"] for p in (5, 50, 95)]
    qn = [(v - rng[0]) / (rng[1] - rng[0]) for v in q]
    y = ["logP", "logTw", "c_cap", "f_camo"].index(k)
    d0.plot([0.05, 0.95], [y + 0.15] * 2, color="grey", lw=5, alpha=0.4)
    d0.plot([qn[0], qn[2]], [y - 0.15] * 2, color=col, lw=5); d0.plot(qn[1], y - 0.15, "k|", ms=12)
    d0.text(0.0, y + 0.33, lab + f"  (KL = {base[k]['KL_post_vs_prior']:.3f})", fontsize=7)
d0.set_yticks([]); d0.set_xlim(-0.02, 1.02); d0.set_ylim(-0.6, 3.7)
d0.set_xlabel("position in prior range; grey prior, colour posterior (5–95 %)")
d0.set_title("(d) what silence identifies (E43 baseline)", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP10_overview.png"), dpi=160)
print("ok")
