"""
CLAUDE-DNUM E25 — NEON CP05 V05-D: Benchtop Specification v2.0 under the E20 compound faults, matched internal models.

Plant: E11/E16/E20 two-node model at full scale (1:1000 bench = same dynamics; 22 W/K bench <-> 2.2e4 W/K here).
Fault-window exchanger conductance G_f in {2.2e4, 4.5e4} W/K (NEON v2.0 gates: 22 W/K -> Te_max <= 390 K and >= 63 %
fault-window work; 45 W/K -> >= 75 %).
Controllers (1 Hz, saturation [0, P_nom]); every model-based controller uses the SAME internal model (G_hat, nominal
eps_fault, leak, and pump heat f_p P_nom G_hat/G_nom):
  neon2   NEON v2.0: P = clip(G_hat (T_set - Tr) + k_p (T_set - Te) - P_pump_hat, 0, P_nom), T_set = 390 - margin
  mpc     largest constant P over H = 120 s whose predicted Te <= T_set (internal model incl. pump heat)
  ideal   steady-state bound: the largest constant P for which the true plant's fault steady state Te <= 390 K
Scenarios as E20 plus margins {2, 3} K.  3 noise seeds where noise is present.
Output: DATA/E25_benchtop_v2.json
"""
import json, os, platform, sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from E11_thermal_qualification import BASE, steady, SIG
from E20_robust_control import predict_ok

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def coeffs(p, t, eps_f_true, Gf):
    if t < p["t_fault"]:
        return p["G_nom"], p["eps_nom"], p["leak_nom"]
    if t < p["t_fault"] + 30:
        return p["G_fault"], eps_f_true, p["leak_fault"]
    if t < p["t_end_fault"]:
        return Gf, eps_f_true, p["leak_fault"]
    return p["G_nom"], p["eps_nom"], p["leak_nom"]


def sim(p, ctl, Gf, margin, noise=0.0, bias=0.0, g_err=0.0, eps_err=0.0, fpump=0.0, seed=0, dt=0.1, kp=2e5):
    rng = np.random.default_rng(seed)
    Te, Tr = steady(p)
    epsT = p["eps_fault"] * (1 - eps_err)
    Tset = p["T_lim"] - margin
    peak, Wf, Wr, P = Te, 0.0, 0.0, p["P_nom"]
    tg = p["t_fault"] + 30
    for i in range(int(p["t_end"] / dt)):
        t = i * dt
        G, eps, leak = coeffs(p, t, epsT, Gf)
        if t >= tg and abs(t - round(t)) < dt / 2:
            mTe = Te - bias + rng.normal(0, noise); mTr = Tr + rng.normal(0, noise)
            Gh = G * (1 + g_err); infault = t < p["t_end_fault"]
            Pp_hat = fpump * p["P_nom"] * Gh / p["G_nom"]
            if ctl == "neon2":
                P = min(max(Gh * (Tset - mTr) + kp * (Tset - mTe) - Pp_hat, 0.0), p["P_nom"])
            elif ctl == "mpc":
                em = p["eps_fault"] if infault else p["eps_nom"]; lm = p["leak_fault"] if infault else p["leak_nom"]
                lo, hi = 0.0, p["P_nom"]
                if predict_ok(p, mTe, mTr, hi, Gh, em, lm, Tset, fpump=fpump):
                    P = hi
                else:
                    for _ in range(12):
                        mid = 0.5 * (lo + hi)
                        lo, hi = (mid, hi) if predict_ok(p, mTe, mTr, mid, Gh, em, lm, Tset, fpump=fpump) else (lo, mid)
                    P = lo
        elif t < tg:
            P = p["P_nom"]
        Qs = leak * p["alpha"] * p["S"] * p["A_r"]; Pp = fpump * p["P_nom"] * G / p["G_nom"]

        def f(y):
            a, b = y; Qt = G * (a - b)
            return np.array([(P + Pp - Qt) / p["C_e"], (Qt + Qs - eps * SIG * p["A_r"] * (b ** 4 - 81)) / p["C_r"]])
        y = np.array([Te, Tr]); k1 = f(y); k2 = f(y + dt / 2 * k1); k3 = f(y + dt / 2 * k2); k4 = f(y + dt * k3)
        Te, Tr = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if p["t_fault"] <= t < p["t_end_fault"]:
            Wf += P * dt
        elif t >= p["t_end_fault"]:
            Wr += P * dt
        peak = max(peak, Te)
    return dict(peak=peak, fault_work=Wf / (p["P_nom"] * 900), recovery_work=Wr / (p["P_nom"] * (p["t_end"] - p["t_end_fault"])))


def steady_bound(p, Gf, eps_err=0.0, fpump=0.0, Tmax=390.0):
    """largest constant electronics load whose fault steady state keeps Te <= Tmax (true plant)."""
    eps = p["eps_fault"] * (1 - eps_err); Qs = p["leak_fault"] * p["alpha"] * p["S"] * p["A_r"]
    def Te_ss(P):
        Q = P + fpump * p["P_nom"] * Gf / p["G_nom"]
        Tr = brentq(lambda T: Q + Qs - eps * SIG * p["A_r"] * (T ** 4 - 81), 3, 2000)
        return Tr + Q / Gf
    if Te_ss(0) > Tmax:
        return 0.0
    if Te_ss(p["P_nom"]) <= Tmax:
        return 1.0
    return brentq(lambda P: Te_ss(P) - Tmax, 0, p["P_nom"]) / p["P_nom"]


if __name__ == "__main__":
    p = BASE
    scen = {"nominal": {}, "noise1K": dict(noise=1.0), "bias1K+noise1K": dict(noise=1.0, bias=1.0),
            "eps_fault-10%": dict(eps_err=0.1), "compound": dict(noise=1.0, bias=1.0, g_err=0.1, eps_err=0.1),
            "compound+pump2%": dict(noise=1.0, bias=1.0, g_err=0.1, eps_err=0.1, fpump=0.02)}
    res, sb = {}, {}
    for Gf in [2.2e4, 4.5e4]:
        for name, kw in scen.items():
            sb[f"{Gf:g}|{name}"] = steady_bound(p, Gf, kw.get("eps_err", 0.0), kw.get("fpump", 0.0))
            for ctl in ["neon2", "mpc"]:
                for margin in [2.0, 3.0]:
                    runs = [sim(p, ctl, Gf, margin, seed=s, **kw) for s in range(3 if kw.get("noise") else 1)]
                    key = f"{Gf:g}|{name}|{ctl}|m{margin:g}"
                    res[key] = dict(peak_max=max(r["peak"] for r in runs), fault_work=float(np.mean([r["fault_work"] for r in runs])),
                                    fault_work_min=float(min(r["fault_work"] for r in runs)),
                                    recovery_work=float(np.mean([r["recovery_work"] for r in runs])))
                    print(key, {k: round(v, 4) for k, v in res[key].items()}, "ss_bound", round(sb[f"{Gf:g}|{name}"], 4), flush=True)
    gates = {}
    for key, v in res.items():
        Gf = float(key.split("|")[0]); need = 0.63 if Gf < 3e4 else 0.75
        gates[key] = dict(peak_ok=v["peak_max"] <= 390.0, work_ok=v["fault_work_min"] >= need, required_work=need)
    out = dict(experiment="E25", python=platform.python_version(), numpy=np.__version__, results=res, steady_bounds=sb, gates=gates)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E25_benchtop_v2.json"), "w"), indent=1, default=float)


def required_G(p, need, eps_err, fpump, Tmax):
    """smallest fault conductance whose steady-state bound reaches `need` (None if unreachable below 1e6 W/K)."""
    f = lambda G: steady_bound(p, G, eps_err, fpump, Tmax) - need
    return brentq(f, 1e3, 1e6) if f(1e6) > 0 else None


if __name__ == "__main__":
    reqs = {}
    for need in [0.63, 0.75]:
        for lab, ee, fp in [("nominal", 0.0, 0.0), ("eps-10%", 0.1, 0.0), ("eps-10%+pump2%", 0.1, 0.02)]:
            for Tm in [390.0, 387.0]:
                reqs[f"{need}|{lab}|Tmax{Tm:g}"] = required_G(p, need, ee, fp, Tm)
    out["required_G_steady"] = reqs
    out["note"] = "required_G_steady: steady-state (900 s fault-window) bound; transient work slightly exceeds it (heat capacity)"
    json.dump(out, open(os.path.join(ROOT, "DATA", "E25_benchtop_v2.json"), "w"), indent=1, default=float)
    print(json.dumps(reqs, indent=1))
