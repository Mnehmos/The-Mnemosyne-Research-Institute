"""CP30 figures (all CALCULATED from DATA/*.json or re-integrated E167 equations; nothing drawn by hand).
FIGURES/CLAUDE-DNUM-CP30_overview.png:
 (a) E171: CP29 v_req vs corrected v_req = chi_b / Dchi_light, and its dependence on the transition window;
 (b) E172: lag of the local transition behind the density crossing vs apparent front speed V (local response = V -> inf limit);
 (c) E173: Hadamard test, log10 RMS amplitude at t = 2 vs resolution N for c_s^2 = -0.05 (spin-tied fluid sign) and +0.05;
 (d) E175 Lemma W_c: R_* vs H_ext / H_in (obstruction radius; none when H_ext^2 >= H_in^2 + kappa^2).
FIGURES/CLAUDE-DNUM-CP30_conformal.png: COMPUTED conformal (chi, eta) diagram of the E167 sustained-expansion closed FRW model:
 future-trapped (red) / past-trapped (blue) / untrapped (white) points from C = (adot^2 + 1) sin^2 chi; boundaries chi_b;
 the future light cone of the centre at the transition onset (sigma = 0.9 v) and the transition end (sigma = 0.1 v) [E171];
 the last ingoing parent ray that still reaches the centre before the end of the run [E176]."""
import json, os, sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
OUT = os.path.join(ROOT, "FIGURES")
e171, e172, e173, e175 = D("E171_causal_front_correction.json"), D("E172_distributed_transitions.json"), D("E173_wellposedness_gate.json"), D("E175_176_cosmological_parent.json")

fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a = ax[0, 0]
labels, cp, co = [], [], []
for c in e171["cases"]:
    for b in c["boundaries"]:
        if "principal" in b:
            labels.append(f"{c['label'][:9]}\nchi={b['chi_b']}"); cp.append(b["cp29_stored"]); co.append(b["v_req_corrected"])
xx = np.arange(len(labels))
a.bar(xx - 0.2, cp, 0.4, color="#d62728", label="CP29: R_b(t_i)/dt (withdrawn)")
a.bar(xx + 0.2, co, 0.4, color="#1f77b4", label="E171: chi_b / int dt/a (0.9v->0.1v window)")
for i, c in enumerate(e171["cases"]):
    for j, b in enumerate([b for b in c["boundaries"] if "principal" in b]):
        a.plot(2 * i + j + 0.2, b["sensitivity"]["0.99->0.01"], "kv", ms=5)
a.plot([], [], "kv", label="E171, 0.99v->0.01v window")
a.axhline(1, c="k", ls="--", lw=0.8); a.set_xticks(xx); a.set_xticklabels(labels, fontsize=7); a.set_ylabel("required front speed / c"); a.legend(fontsize=6.5)
a.set_title("(a) E171: corrected causal criterion; 2 of 4 trapped boundaries need v < c,\nand the answer depends on the transition window", fontsize=8)

b = ax[0, 1]
rows = e172["posthoc_lag_vs_front_speed"]
Vm = [math.sqrt(r["V_range"][0] * min(r["V_range"][1], 30)) for r in rows]
b.semilogx(Vm, [r["lag_mean"] for r in rows], "o-", c="#2ca02c", label="1+1 field: mean lag")
b.fill_between(Vm, [r["lag_min"] for r in rows], [r["lag_max"] for r in rows], color="#2ca02c", alpha=0.2, label="min–max")
b.axhline(e172["lag_hom"], c="k", ls="--", lw=0.8, label="gradient-free (homogeneous) lag")
b.axvline(1, c="0.5", ls=":", lw=0.8); b.set_xlabel("apparent front speed V = L/|x|"); b.set_ylabel("t_tr - t_c"); b.legend(fontsize=7)
b.set_title("(b) E172: a density-triggered transition needs no front from the centre;\nlocal response holds for V >> 1, fails near V ~ c", fontsize=8)

c = ax[1, 0]
c.plot([x["N"] for x in e173["hadamard"]], [x["log10_rms"] for x in e173["hadamard"]], "o-", c="#d62728", label="c_s^2 = -0.05 (spin-tied dust sign)")
c.plot([x["N"] for x in e173["control"]], [x["log10_rms"] for x in e173["control"]], "s-", c="#1f77b4", label="c_s^2 = +0.05 (control)")
c.set_xscale("log", base=2); c.set_xlabel("grid points N"); c.set_ylabel("log10 RMS amplitude at t = 2 (initial 1e-10)"); c.legend(fontsize=7)
tr = e173["e167_trajectory"]
c.set_title(f"(c) E173 gate: spin-tied fluid c_s^2 < 0 on {100*tr['frac_negative']:.0f}% and > 1 on {100*tr['frac_superluminal']:.0f}% of the\nE167 path: Hadamard ill-posed -> inhomogeneous evolution stopped (VO13)", fontsize=8)

d = ax[1, 1]
Hin, kap, dM = 1.0, 0.1, 1.0
He = np.linspace(0, 1.2, 400); den = Hin**2 + kap**2 - He**2
Rs = np.where(den > 0, (2 * dM / np.maximum(den, 1e-12))**(1 / 3), np.nan)
d.semilogy(He / Hin, Rs, c="#9467bd")
d.axvline(math.sqrt(Hin**2 + kap**2) / Hin, c="k", ls="--", lw=0.8); d.text(1.0, 2, "no obstruction:\nshell co-moves with\na faster parent", fontsize=7)
d.set_xlabel("H_ext / H_in"); d.set_ylabel("R_* (obstruction radius), dM = 1, kappa = 0.1")
d.set_title("(d) E175 Lemma W_c: in an expanding parent the Farhi–Guth-type bound\npersists with M -> dM and H_in^2 -> H_in^2 - H_ext^2", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP30_overview.png"), dpi=150); plt.close(fig)

# computed conformal diagram (E167 sustained run)
from E167_phase_transition_engine import model
mu, lam, Mc2 = 0.3, 0.3**2 / 20, 5.0 / 0.09
md = model(mu, lam, Mc2); v = md["v"]
f = lambda aa: md["A"](v) * md["n0"] / aa**3 - md["B"] / aa**6 - 3 / aa**2
ag = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in ag])
i = next(i for i in range(len(ag) - 1) if fv[i] > 0 >= fv[i + 1]); a0 = brentq(f, ag[i], ag[i + 1], xtol=1e-15)
rhs = lambda t, y: md["rhs"](t, y[:4]) + [math.exp(-y[0])]
up = lambda t, y: y[1] if t > 1e-6 else -1.0; up.direction = 1; up.terminal = True
s1 = solve_ivp(rhs, (0, 400), [math.log(a0), 0, v * (1 - 1e-9), 0, 0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[up], dense_output=True)
yb = s1.y_events[0][0]; tb = s1.t_events[0][0]
evN = lambda t, y: y[0] - yb[0] - 30; evN.terminal = True
s2 = solve_ivp(rhs, (tb, tb + 400), list(yb + np.array([0, 1e-14, 0, 0, 0])), method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[evN], dense_output=True)
T = np.concatenate([s1.t, s2.t[1:]]); Y = np.concatenate([s1.y, s2.y[:, 1:]], axis=1)
eta = Y[4]; adot = np.exp(Y[0]) * Y[1]
w = e171["cases"][0]["windows"]["0.9->0.1 (E167)"]
eta_i = float(s1.sol(w["t1"])[4]); eta_f = float(s1.sol(w["t2"])[4]); eta_b = float(yb[4]); eta_end = float(eta[-1])
chi = np.linspace(0, math.pi / 2, 300)
fig, ax = plt.subplots(figsize=(6.6, 7.2))
E, Cg = np.meshgrid(eta, chi, indexing="ij")
AD = np.repeat(adot[:, None], len(chi), axis=1)
C = (AD**2 + 1) * np.sin(Cg)**2
state = np.where(C > 1, np.where(AD < 0, -1, 1), 0)
ax.contourf(Cg, E, state, levels=[-1.5, -0.5, 0.5, 1.5], colors=["#f4a6a6", "white", "#a6c8f4"])
for cb in (0.05, 0.3, 0.8, 1.3):
    ax.axvline(cb, c="k", lw=0.6, ls=":"); ax.text(cb + 0.01, eta[0] + 0.02, f"chi_b={cb}", fontsize=6, rotation=90)
ax.plot(chi, eta_i + chi, "g-", lw=1.2, label="future light cone of the centre at sigma = 0.9 v")
ax.axhline(eta_f, c="g", ls="--", lw=0.9, label="transition end (sigma = 0.1 v)")
ax.axhline(eta_b, c="k", lw=0.8, label="bounce")
ax.plot(chi, eta_end - chi, "m-", lw=1.2, label="last ingoing ray reaching the centre by the run end")
ax.set_xlabel("comoving chi"); ax.set_ylabel("conformal time eta"); ax.set_xlim(0, math.pi / 2); ax.set_ylim(eta[0], eta_end + 0.05)
ax.legend(fontsize=6.5, loc="upper right")
ax.set_title("E167 child (sustained run): COMPUTED conformal diagram. Red = future-trapped,\nblue = past-trapped (anti-trapped), white = untrapped. Light rays are 45 deg lines.", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "CLAUDE-DNUM-CP30_conformal.png"), dpi=150)
print("ok", eta_i, eta_f, eta_b, eta_end)
