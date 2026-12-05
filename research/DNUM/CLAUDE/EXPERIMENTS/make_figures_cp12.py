"""CP12 figure: (a) E52 per-shell max lapse jump vs mass ratio q; (b) E54 detection distance vs radiator T;
(c) E55 maximum sustainable D (unstable-orbit station-keeping) vs mission time; (d) E57 Penrose efficiency vs splitting radius."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
e52, e54, e55, e57 = D("E52_layered_cavity_stability.json"), D("E54_cold_waste_heat.json"), D("E55_nonlinear_orbit_control.json"), D("E57_extraction_cycle.json")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
a0 = ax[0, 0]; A = e52["A_per_shell"]; qs = sorted(A, key=lambda k: float(k.split("=")[1])); qv = [float(k.split("=")[1]) for k in qs]
for cls, col in [("DEC", "C1"), ("causal_stable", "C3"), ("collisionless_stable", "C2")]:
    a0.plot(qv, [A[k][cls]["j"] for k in qs], "o-", color=col, ms=4, label=cls.replace("_", " "))
a0.axhline(1, color="k", lw=0.6); a0.set_xlabel("q = m_in / m_out"); a0.set_ylabel("max lapse jump per shell")
a0.set_title(f"(a) E52 layered cavities: D_core = ∏ jumps (6-shell stack: {e52['B_stack']['D_core']:.0f})", fontsize=9); a0.legend(fontsize=7)
b0 = ax[0, 1]; C = e54["C_observability"]
for P, col in [(1e26, "C0"), (1e28, "C1"), (1e30, "C3")]:
    Ts = [3.5, 5, 10, 30, 100, 300, 3000]
    b0.plot(Ts, [C[f"P={P:g}|T={T:g}"]["best_dmax_pc"] for T in Ts], "o-", color=col, label=f"P = {P:g} W")
b0.axhline(1.5e4, color="k", ls=":", lw=0.8, label="~Galactic scale")
b0.set_xscale("log"); b0.set_yscale("log"); b0.set_xlabel("radiator temperature (K)"); b0.set_ylabel("best all-sky survey d_max (pc)")
b0.set_title("(b) E54 cold radiators vs real survey limits (synthetic sources)", fontsize=9); b0.legend(fontsize=7)
c0 = ax[1, 0]; L = e55["D_lifecycle"]
for spin, M, col in [("a=0.998", "4e6 Msun", "C0"), ("a=0.998", "1e10 Msun", "C3"), ("a=0.0", "4e6 Msun", "C2")]:
    for sgm, ls in [(0.001, "-"), (1.0, "--")]:
        Tt = [1e3, 1e6, 1e9]
        c0.plot(Tt, [max(L[f"{spin}|{M}|T={t:g}yr|sigma={sgm}m"]["D_max_unstable_orbit"], 1e-6) for t in Tt], "o" + ls, color=col, ms=4,
                label=f"{spin}, {M}, σ = {sgm:g} m")
c0.axhline(e55["A_spectrum"]["a=0.998"]["D_isco"], color="k", ls=":", label="passive stable orbit (ISCO, a=0.998)")
c0.axhline(1, color="grey", lw=0.6); c0.set_xscale("log"); c0.set_yscale("log"); c0.set_ylim(1e-2, 1e8)
c0.set_xlabel("outside mission time (yr)"); c0.set_ylabel("max sustainable D (mass ratio 10, photon rocket)")
c0.set_title("(c) E55 station-keeping on unstable orbits", fontsize=9); c0.legend(fontsize=6)
d0 = ax[1, 1]
for a, col in [("a=0.99", "C0"), ("a=0.998", "C1"), ("a=0.99999", "C3")]:
    rows = [r for r in e57["A_penrose"][a] if r.get("eta_max") is not None]
    d0.plot([r["r"] for r in rows], [r["eta_max"] for r in rows], "o-", color=col, label=a)
d0.axhline((np.sqrt(2) - 1) / 2, color="k", ls=":", label="Wald/Chandrasekhar 0.207")
d0.set_xlabel("splitting radius r/M"); d0.set_ylabel("max Penrose efficiency (feasible fates)")
d0.set_title("(d) E57 mechanical Penrose split (captured & escaping photons checked)", fontsize=9); d0.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP12_overview.png"), dpi=150)
