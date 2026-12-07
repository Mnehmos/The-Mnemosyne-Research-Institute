"""CP29 figures (all panels CALCULATED from DATA/*.json; nothing drawn by hand).
FIGURES/CLAUDE-DNUM-CP29_overview.png :
 (a) E162 required negative-energy power to untrap the exterior within the survival window, in Planck luminosities;
 (b) E163 phantom thick-wall solutions: integrated DEC deficit vs |ADM mass| (all have M < 0);
 (c) E167 phase-transition engine: required front speed v_req = R_b / dt_transition at four boundary radii (v_req > 1 = superluminal);
 (d) E166 max ln q (inner-horizon blueshift exponent) vs trapped duration, with slope kappa_- line.
FIGURES/CLAUDE-DNUM-CP29_causal.png : COMPUTED causal diagram for the E166 compact trapped region (duration 40):
 outgoing null rays integrated from the regular centre (label u = launch advanced time), ingoing rays v = const,
 chart compactified U = arctan(u/s), V = arctan(v/s), T = V + U, X = V - U; points with F(v,r) < 0 (trapped) in red.
 NOTE: u labels rays by their launch time at the centre, not by retarded time at infinity; the chart is conformal to the
 (u, v) double-null chart of the computed region only."""
import json, os, sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
from E166_dynamical_horizons import F as F166
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")

e162, e163, e166, e167 = D("E162_defocusing_budget.json"), D("E163_164_thick_boundary.json"), D("E166_dynamical_horizons.json"), D("E167_phase_transition_engine.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))

a = ax[0, 0]
labels = sorted({r["rho_c_label"] for r in e162["required_luminosity"]})
for k, lab in enumerate(labels):
    rows = [r for r in e162["required_luminosity"] if r["rho_c_label"] == lab]
    a.loglog([r["M_msun"] for r in rows], [r["over_planck_luminosity"] for r in rows], "o-", label=f"rho_c = {lab}")
a.set_xlabel("M / M_sun"); a.set_ylabel("required |dm/dv| c^2 / L_P"); a.legend(fontsize=7)
a.set_title("(a) E162 / Lemma E: mass loss >= m - r/2 inside the survival window\nneeds 1e33–1e63 Planck luminosities of negative energy", fontsize=8)

b = ax[0, 1]
ph = e163["posthoc_phantom_signed"]
b.loglog([-x["M"] for x in ph], [x["deficit"] for x in ph], "s", c="#d62728", label="phantom thick-wall solutions (12)")
xx = np.geomspace(0.1, 3e18, 10); b.loglog(xx, xx, "k--", lw=0.7, label="deficit = |M|")
b.set_xlabel("|M_ADM|  (all M_ADM < 0)"); b.set_ylabel("integrated DEC deficit"); b.legend(fontsize=7)
b.set_title("(b) E163: thick walls redistribute, not remove, negative energy;\nevery R-monotone phantom solution has negative ADM mass", fontsize=8)

c = ax[1, 0]
for r in e167["runs"]:
    bs = [x for x in r.get("boundaries", []) if x.get("v_req") is not None]
    if not bs: continue
    tr = [("trapped" in x["classification"]) or ("sustained" in x["classification"] and x["v_req"] > 1) for x in bs]
    c.plot(range(len(bs)), [x["v_req"] for x in bs], "o-", label=f"mu={r['mu']}, lam={r['lam']:.4g}, nt={int(r['nt'])}: {r['outcome'][:22]}")
c.axhline(1, c="k", ls="--", lw=0.8); c.text(0.05, 1.05, "speed of light", fontsize=7)
c.set_xticks(range(4)); c.set_xticklabels(["chi_b=0.05", "0.3", "0.8", "1.3"])
c.set_ylabel("v_req = R_b / dt_transition"); c.legend(fontsize=6)
c.set_title("(c) E167: a homogeneous transition completes across a trapped ball\nonly with a superluminal front (v_req > 1 for the trapped boundaries)", fontsize=8)

d = ax[1, 1]
dur = [x["duration"] for x in e166["runs"]]; B = [x["max_lnq"] for x in e166["runs"]]
d.plot(dur, B, "o", c="#1f77b4", label="max ln q over 240 rays")
k = e166["kappa_minus"]; d.plot(dur, np.array(dur) * k + (B[0] - k * dur[0]), "k--", label=f"slope kappa_- = {k:.4f}")
d.set_xlabel("trapped-region duration"); d.set_ylabel("max ln q"); d.legend(fontsize=7)
d.set_title(f"(d) E166: no Cauchy horizon (all rays escape), but blueshift\nstill grows as e^(kappa_- dv): fitted slope {e166['slope']:.4f}", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP29_overview.png"), dpi=150); plt.close(fig)

# computed causal diagram
v1, v2 = e166["diagram_v1v2"]; s = 25.0
fig, ax = plt.subplots(figsize=(6.4, 7.2))
for ray in e166["diagram_rays"]:
    u = ray["u"]; v = np.array(ray["v"]); r = np.array(ray["r"])
    U = math.atan(u / s); V = np.arctan(v / s); T = V + U; X = V - U
    ax.plot(X, T, "-", c="#1f77b4", lw=0.6)
    tr = np.array([F166(vv, rr, v1, v2) < 0 for vv, rr in zip(v, r)])
    ax.plot(X[tr], T[tr], ".", c="#d62728", ms=2.5)
vmax = max(max(x["v"]) for x in e166["diagram_rays"])
for v in np.linspace(0, vmax, 14):
    V = math.atan(v / s); us = np.linspace(0, v, 50); U = np.arctan(us / s)
    ax.plot(V - U, V + U, "-", c="0.75", lw=0.5)
ax.plot([0, 0], [0, 2 * math.atan(vmax / s)], "k-", lw=1.2); ax.text(0.01, 0.05, "regular centre r = 0", rotation=90, fontsize=7)
for vv, lab in ((v1, "m(v) switched on"), (v2, "m(v) switched off")):
    V = math.atan(vv / s); ax.plot([0, V], [2 * V, V], ":", c="k", lw=0.8); ax.text(V / 2, 1.5 * V, lab, fontsize=7)
ax.set_xlabel("X = V - U"); ax.set_ylabel("T = V + U")
ax.set_title("E166 COMPUTED causal diagram (duration 40): blue = outgoing rays from the centre,\ngrey = ingoing v = const, red = trapped points F < 0. Every outgoing ray escapes to r = 60:\nno event horizon, no Cauchy horizon in the computed domain.", fontsize=8)
ax.set_aspect("equal"); fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP29_causal.png"), dpi=150)
print("ok")
