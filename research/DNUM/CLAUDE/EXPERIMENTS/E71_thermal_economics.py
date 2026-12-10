"""
CLAUDE-DNUM E71 — Directive 19 item 7: is the ~29 K blind spot still optimal once engineering costs are included?

Inputs: E63 detection-distance curves d(T) for a 1e26 W grey radiator (synthetic sources, real survey limits, plane
factor 1), scaled as d ∝ sqrt(P). Background T_bg = 4 K (local ISRF floor, E54).
A  Refrigeration theorem: computing at T_c < T_r and pumping to T_r (Carnot) costs exactly k T_r ln 2 per erased bit at
   the radiator; the bit cost is set by the REJECTION temperature, so refrigeration never beats computing at T_r.
B  Energy-limited objective (fixed P): minimise detectability -> argmin d(T) (28.6 K with sub-mm coverage); radiator mass
   mu P / (sigma (T^4 - T_bg^4)).
C  Bit-rate-limited objective (fixed Landauer rate B): P = B k T ln2, d ∝ sqrt(T) d1(T): argmin shifts.
D  Pareto fronts (radiator mass vs detection distance) at fixed B, and the mass premium of the stealth optimum.
Synthetic sensitivity study only — not an empirical exclusion.
Output: DATA/E71_thermal_economics.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sig, kB = 5.670374419e-8, 1.380649e-23
out = dict(experiment="E71", python=platform.python_version())
e63 = json.load(open(os.path.join(ROOT, "DATA", "E63_thermal_blind_spots.json")))
T = np.array(e63["T_grid"]); Tbg = 4.0; mu = 1.0
curves = {s: np.array(e63["A_blind_spots"][f"P=1e+26|fplane=1|{s}"]["dmax_curve_pc"], float) for s in ["MIR", "MIR+FIR", "MIR+FIR+submm"]}
Tmax_inband = 1000.0                     # E63 models MIR/FIR/sub-mm only; no NIR/optical (2MASS, Gaia) surveys
ok_all = T > Tbg * 1.05
ok = ok_all & (T <= Tmax_inband)

# A refrigeration
A = {}
for Tr in [30.0, 300.0]:
    for Tc in [3.0, 10.0, Tr]:
        if Tc > Tr: continue
        e_bit_at_Tc = kB * Tc * np.log(2); work = e_bit_at_Tc * (Tr / Tc - 1)
        A[f"Tr={Tr:g}|Tc={Tc:g}"] = dict(heat_at_Tr_per_bit_over_kTr_ln2=(e_bit_at_Tc + work) / (kB * Tr * np.log(2)))
out["A_refrigeration"] = A

def argmin_T(y):
    yy = np.where(ok & np.isfinite(y) & (y > 0), y, np.inf); i = int(np.argmin(yy)); return float(T[i]), float(yy[i])
B, C, D = {}, {}, {}
for sname, d1 in curves.items():
    Tb, db = argmin_T(d1)
    m_per_W = mu / (sig * (T**4 - Tbg**4))
    yy = np.where(ok_all & np.isfinite(d1) & (d1 > 0), d1, np.inf); ig = int(np.argmin(yy))
    B[sname] = dict(T_global_argmin_K=float(T[ig]), d_global_pc=float(yy[ig]), T_opt_K=Tb, d_pc_at_1e26W=db, radiator_kg_per_W_at_opt=float(np.interp(Tb, T, m_per_W)),
                    radiator_kg_per_W_at_300K=float(mu / (sig * (300**4 - Tbg**4))),
                    mass_premium_vs_300K=float(np.interp(Tb, T, m_per_W) / (mu / (sig * (300**4 - Tbg**4)))),
                    d_ratio_300K_over_opt=float(np.interp(300, T, d1) / db))
    # fixed bit rate: P = B k T ln2; take B such that P = 1e26 W at 300 K
    Bbit = 1e26 / (kB * 300 * np.log(2))
    P_T = Bbit * kB * T * np.log(2)
    dB = d1 * np.sqrt(P_T / 1e26)
    TcB, dcB = argmin_T(dB)
    mass_B = mu * P_T / (sig * (T**4 - Tbg**4))
    C[sname] = dict(T_opt_K=TcB, d_pc=dcB, power_W=float(np.interp(TcB, T, P_T)), radiator_mass_kg=float(np.interp(TcB, T, mass_B)),
                    radiator_mass_kg_at_300K=float(np.interp(300, T, mass_B)), d_pc_at_300K=float(np.interp(300, T, dB)))
    # Pareto front (mass, d) over T at fixed bit rate
    pts = sorted([(float(mass_B[i]), float(dB[i]), float(T[i])) for i in range(T.size) if ok[i] and np.isfinite(dB[i]) and dB[i] > 0])
    front = []; best = np.inf
    for m, d, t in pts:
        if d < best: front.append(dict(mass_kg=m, d_pc=d, T_K=t)); best = d
    D[sname] = front
out["B_energy_limited"] = B
out["C_bit_rate_limited"] = C
out["D_pareto_fixed_bits"] = D
out["hot_end_caveat"] = ("E63 has no near-IR/optical survey limits, so radiators hotter than ~1000 K are under-detected in the "
                         "model; the full-grid minimum at the hot end is an artefact. Optimisation restricted to T <= 1000 K. "
                         "The 28.6 K minimum is LOCAL (between MIR and sub-mm coverage).")
out["note"] = ("Bit rate fixed at the value that needs 1e26 W at 300 K (Landauer). Survey coverage decides the answer: "
               "with MIR-only surveys the coldest radiators win; with sub-mm coverage there is an interior optimum. "
               "Grey radiators, plane factor 1, synthetic sources.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E71_thermal_economics.json"), "w"), indent=1, default=float)
print(A)
for k, v in B.items(): print("B", k, {a: (f"{b:.3g}" if isinstance(b, float) else b) for a, b in v.items()})
for k, v in C.items(): print("C", k, {a: (f"{b:.3g}" if isinstance(b, float) else b) for a, b in v.items()})
for k, v in D.items(): print("D", k, len(v), [(f'{p["mass_kg"]:.2g}', round(p["d_pc"]), round(p["T_K"], 1)) for p in v[:: max(1, len(v) // 6)]])
