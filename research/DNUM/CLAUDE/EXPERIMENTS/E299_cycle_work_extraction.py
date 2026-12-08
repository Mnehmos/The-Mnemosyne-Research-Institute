"""
CLAUDE-DNUM E299 — work extraction from externally prescribed expansion–contraction cycles (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run). Classical field modes; DRIVEN, not autonomous.
Mode of a minimally coupled scalar (mass m = 1) in a prescribed flat FRW background with a load (damping into a load):
    φ̈ + 3Hφ̇ + ω²φ = −γφ̇,  ω² = k²/a² + m²,  a = exp[(H0P/2π)(1 − cos 2πt/P)],  H = H0 sin 2πt/P,  H0 = π ln(a_max)/P.
Comoving energy E = a³(½φ̇² + ½ω²φ²); dE/dt = P_drive − P_load,
    P_drive = a³[−(3/2)Hφ̇² + (3/2)Hω²φ² + ½(ω²)˙φ²]  (supplied by the prescribed metric = external source),  P_load = γa³φ̇².
Initial state: vacuum-variance amplitude, random-phase average taken exactly as the mean of the two quadratures
(φ, φ̇) = (A, 0) and (0, Aω0), A² = 1/(2ω0) (ħ = 1). 20 cycles.
E299a balance; E299b conformal control (χ = aφ, ξ = 1/6, m = 0) and adiabatic limit; E299c map; E299d back-reaction ratio.
Output: DATA/E299_cycle_work.json
"""
import json, os, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
NCYC = 20


def bg(t, P, amax):
    H0 = math.pi * math.log(amax) / P; ph = 2 * math.pi * t / P
    a = math.exp(H0 * P / (2 * math.pi) * (1 - math.cos(ph))); H = H0 * math.sin(ph)
    Hdot = H0 * 2 * math.pi / P * math.cos(ph)
    return a, H, Hdot


def mode(args):
    P, amax, k, gam, m = args
    w0 = math.sqrt(k * k + m * m); A = math.sqrt(1 / (2 * w0)) if w0 > 0 else 1.0
    def f(t, y):
        phi, pi, Wd, Wl = y; a, H, _ = bg(t, P, amax); w2 = k * k / a**2 + m * m; dw2 = -2 * k * k * H / a**2
        a3 = a**3
        return [pi, -3 * H * pi - w2 * phi - gam * pi,
                a3 * (-1.5 * H * pi * pi + 1.5 * H * w2 * phi * phi + 0.5 * dw2 * phi * phi), gam * a3 * pi * pi]
    def E(t, phi, pi):
        a, H, _ = bg(t, P, amax); return a**3 * (0.5 * pi * pi + 0.5 * (k * k / a**2 + m * m) * phi * phi)
    tc = np.arange(0, NCYC + 1) * P; res = []
    for y0 in ([A, 0.0, 0, 0], [0.0, A * w0, 0, 0]):
        s = solve_ivp(f, (0, NCYC * P), y0, method="DOP853", rtol=1e-11, atol=1e-14, t_eval=tc)
        Ec = np.array([E(t, s.y[0, i], s.y[1, i]) for i, t in enumerate(tc)])
        res.append((Ec, s.y[2], s.y[3]))
    Ec = 0.5 * (res[0][0] + res[1][0]); Wd = 0.5 * (res[0][1] + res[1][1]); Wl = 0.5 * (res[0][2] + res[1][2])
    bal = np.abs((Ec - Ec[0]) - (Wd - Wl)); scale = max(np.max(np.abs(Wd)), Ec[0])
    perWl = np.diff(Wl); perWd = np.diff(Wd)
    g10 = Ec[-1] / Ec[10]
    regime = "runaway" if g10 > 2 else "bounded"
    mu = math.log(max(Ec[-1], 1e-300) / Ec[10]) / (10 * P) / 2 if Ec[-1] > 0 else 0.0   # amplitude growth exponent per time
    return dict(P=P, amax=amax, k=k, gamma=gam, m=m, E0=float(Ec[0]), E_end=float(Ec[-1]), W_drive=float(Wd[-1]), W_load=float(Wl[-1]),
                W_load_last5_per_cycle=float(np.mean(perWl[-5:])), W_drive_last5_per_cycle=float(np.mean(perWd[-5:])),
                eff=float(Wl[-1] / Wd[-1]) if Wd[-1] != 0 else None, quanta_per_cycle_last5=float(np.mean(perWl[-5:]) / w0) if w0 > 0 else None,
                balance_rel=float(np.max(bal) / scale), regime=regime, growth_mu=mu, dE_rel_no_load=float(Ec[-1] / Ec[0] - 1))


def conformal_control(P, amax, k):
    """ξ = 1/6, m = 0: φ̈ + 3Hφ̇ + (k²/a² + R/6)φ = 0, R/6 = ä/a + H² = Ḣ + 2H². χ = aφ obeys χ'' + k²χ = 0 in conformal time,
    so C = (χ'² + k²χ²)/2 with χ' = a d(aφ)/dt is conserved and the comoving energy C/a returns to C at every cycle end."""
    def f(t, y):
        phi, pi = y; a, H, Hd = bg(t, P, amax); return [pi, -3 * H * pi - (k * k / a**2 + Hd + 2 * H * H) * phi]
    A = math.sqrt(1 / (2 * k)); tc = np.arange(0, NCYC + 1) * P; Cs = []
    s = solve_ivp(f, (0, NCYC * P), [A, 0.0], method="DOP853", rtol=1e-12, atol=1e-15, t_eval=tc, dense_output=True)
    tt = np.linspace(0, NCYC * P, 2001); Y = s.sol(tt)
    for i, t in enumerate(tt):
        a, H, _ = bg(t, P, amax); chi = a * Y[0, i]; chip = a * (a * H * Y[0, i] + a * Y[1, i]); Cs.append(0.5 * (chip**2 + k * k * chi**2))
    Cs = np.array(Cs); Eend = []
    for i, t in enumerate(tc):
        a, H, _ = bg(t, P, amax); chi = a * s.y[0, i]; chip = a * (a * H * s.y[0, i] + a * s.y[1, i]); Eend.append(0.5 * (chip**2 + k * k * chi**2) / a)
    Eend = np.array(Eend)
    return dict(P=P, amax=amax, k=k, C_maxdev=float(np.max(np.abs(Cs / Cs[0] - 1))), net_work_per_cycle_max=float(np.max(np.abs(np.diff(Eend))) / Eend[0]))


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E299")
    Ps = np.geomspace(2, 400, 40)
    jobs = [(float(P), am, k, g, 1.0) for am in (1.3, 1.9) for P in Ps for k in (0.0, 0.5, 1.0) for g in (0.0, 0.01, 0.03, 0.1, 0.3)]
    with Pool(2) as p: rows = p.map(mode, jobs, chunksize=4)
    out["rows"] = rows
    out["E299a_balance_max"] = float(max(r["balance_rel"] for r in rows)); out["E299a"] = bool(out["E299a_balance_max"] < 1e-8)
    cc = [conformal_control(float(P), am, k) for am in (1.3, 1.9) for P in (5.0, 20.0, 100.0) for k in (0.5, 1.0)]
    out["E299b_conformal"] = cc; out["E299b_conformal_pass"] = bool(all(c["net_work_per_cycle_max"] < 1e-10 and c["C_maxdev"] < 1e-8 for c in cc))
    ad = sorted([(r["P"], r["amax"], r["k"], abs(r["dE_rel_no_load"])) for r in rows if r["gamma"] == 0.0 and r["k"] == 1.0], key=lambda z: (z[1], z[0]))
    out["E299b_adiabatic"] = ad
    big = [z for z in ad if z[0] >= 200]; out["E299b_adiabatic_largeP_max"] = float(max(z[3] for z in big))
    out["E299b_adiabatic_pass"] = bool(out["E299b_adiabatic_largeP_max"] < 1e-3)
    loaded = [r for r in rows if r["gamma"] > 0]
    out["E299c_all_positive_load"] = bool(all(r["W_load"] > 0 for r in loaded))
    out["E299c_regimes"] = {f"{am}|{g}": dict(runaway=sum(1 for r in rows if r["amax"] == am and r["gamma"] == g and r["regime"] == "runaway"),
                                              n=sum(1 for r in rows if r["amax"] == am and r["gamma"] == g)) for am in (1.3, 1.9) for g in (0.0, 0.01, 0.03, 0.1, 0.3)}
    # best bounded extraction per cycle (quanta per cycle per mode) for each a_max, γ
    best = {}
    for am in (1.3, 1.9):
        for g in (0.01, 0.03, 0.1, 0.3):
            rs = [r for r in rows if r["amax"] == am and r["gamma"] == g and r["regime"] == "bounded"]
            if rs:
                b = max(rs, key=lambda r: r["quanta_per_cycle_last5"]); best[f"{am}|{g}"] = dict(P=b["P"], k=b["k"], quanta_per_cycle=b["quanta_per_cycle_last5"], eff=b["eff"])
    out["E299c_best_bounded"] = best
    # E299d: extracted energy per cycle vs background 3H0²/(8πG) per unit comoving volume (G = 1, per mode; condition for neglecting
    # back-reaction is N_modes·W_cycle ≪ 3H0²/(8π)·V, reported as the mode budget N_max = (3H0²/8π)/W_cycle per unit volume)
    for r in rows:
        H0 = math.pi * math.log(r["amax"]) / r["P"]; r["mode_budget_per_unit_volume"] = (3 * H0 * H0 / (8 * math.pi)) / max(abs(r["W_load_last5_per_cycle"]), 1e-300)
    out["H40_7"] = bool(out["E299a"] and out["E299b_conformal_pass"] and out["E299b_adiabatic_pass"] and out["E299c_all_positive_load"])
    out["language"] = "driven work from the prescribed (external) metric; not autonomous energy production; back-reaction not modelled"
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E299_cycle_work.json"), "w"), indent=1)
    print({k: out[k] for k in ("E299a", "E299a_balance_max", "E299b_conformal_pass", "E299b_adiabatic_largeP_max", "E299b_adiabatic_pass",
                               "E299c_all_positive_load", "H40_7", "wall_s")}, flush=True)
    print(json.dumps(out["E299c_regimes"]), json.dumps(out["E299c_best_bounded"]), flush=True)
