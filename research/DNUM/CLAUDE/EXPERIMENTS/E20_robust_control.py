"""
CLAUDE-DNUM E20 — Controller comparison under compound faults; benchtop practicality (Directive 06 item 10).

Plant: E11/E16 two-node model, fault 3600-4500 s, guard at +30 s, G = 2.2e4 W/K during fault, 3.5e4 after.
Controllers (1 Hz, actuator saturation [0, P_nom]):
  shed     fixed load 0.58 during fault, abrupt restore (NEON CP02)
  shedcap  fixed 0.58, recovery governed by the NEON law (margin 2 K)
  neon     NEON CP03 law, margin 2 K, k_p = 2e5
  mpc      receding-horizon: largest constant P over the next H = 120 s whose predicted Te stays <= T_set
           (internal model uses G_hat and measured temperatures), margin 2 K
Disturbances (compound): sensor noise sigma_n, Te sensor bias b (reads b K low), G_hat error, eps_r fault 10 % worse
than the controller's model, pump heat P_pump = f_p * P_nom * G/G_nom added at the electronics node.
Metrics: worst peak Te over seeds, fault-window and recovery work.
Output: DATA/E20_robust_control.json
"""
import json, os, platform, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from E11_thermal_qualification import BASE, steady, SIG

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def plant_coeffs(p, t, true_eps_fault):
    if t < p["t_fault"]:
        return p["G_nom"], p["eps_nom"], p["leak_nom"]
    if t < p["t_fault"] + 30:
        return p["G_fault"], true_eps_fault, p["leak_fault"]
    if t < p["t_end_fault"]:
        return 2.2e4, true_eps_fault, p["leak_fault"]
    return p["G_nom"], p["eps_nom"], p["leak_nom"]


def predict_ok(p, Te, Tr, P, G, eps, leak, Tset, H=120.0, dt=2.0, fpump=0.0):
    Qs = leak * p["alpha"] * p["S"] * p["A_r"]
    for _ in range(int(H / dt)):
        Qt = G * (Te - Tr)
        Te += dt * (P + fpump * p["P_nom"] * G / p["G_nom"] - Qt) / p["C_e"]
        Tr += dt * (Qt + Qs - eps * SIG * p["A_r"] * (Tr ** 4 - 81)) / p["C_r"]
        if Te > Tset:
            return False
    return True


def sim(p, ctl, noise=0.0, bias=0.0, g_err=0.0, eps_err=0.0, fpump=0.0, seed=0, dt=0.1, margin=2.0, kp=2e5):
    rng = np.random.default_rng(seed)
    Te, Tr = steady(p)
    true_eps_f = p["eps_fault"] * (1 - eps_err)
    Tset = p["T_lim"] - margin
    peak, Wf, Wr, P = Te, 0.0, 0.0, p["P_nom"]
    tg = p["t_fault"] + 30
    for i in range(int(p["t_end"] / dt)):
        t = i * dt
        G, eps, leak = plant_coeffs(p, t, true_eps_f)
        if t >= tg and abs(t - round(t)) < dt / 2:
            mTe = Te - bias + rng.normal(0, noise); mTr = Tr + rng.normal(0, noise)
            Gh = G * (1 + g_err)
            infault = t < p["t_end_fault"]
            if ctl == "shed":
                P = 0.58 * p["P_nom"] if infault else p["P_nom"]
            elif ctl == "shedcap" and infault:
                P = 0.58 * p["P_nom"]
            elif ctl in ("neon", "shedcap"):
                P = min(max(Gh * (Tset - mTr) + kp * (Tset - mTe), 0.0), p["P_nom"])
            elif ctl == "mpc":
                eps_m = p["eps_fault"] if infault else p["eps_nom"]
                leak_m = p["leak_fault"] if infault else p["leak_nom"]
                lo, hi = 0.0, p["P_nom"]
                if predict_ok(p, mTe, mTr, hi, Gh, eps_m, leak_m, Tset, fpump=fpump):
                    P = hi
                else:
                    for _ in range(12):
                        mid = 0.5 * (lo + hi)
                        lo, hi = (mid, hi) if predict_ok(p, mTe, mTr, mid, Gh, eps_m, leak_m, Tset, fpump=fpump) else (lo, mid)
                    P = lo
        elif t < tg:
            P = p["P_nom"]
        Qs = leak * p["alpha"] * p["S"] * p["A_r"]
        Pp = fpump * p["P_nom"] * G / p["G_nom"]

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


if __name__ == "__main__":
    p = BASE
    scen = {"nominal": {}, "noise1K": dict(noise=1.0), "bias1K+noise1K": dict(noise=1.0, bias=1.0),
            "Ghat+10%+noise": dict(noise=1.0, g_err=0.1), "eps_fault-10%": dict(eps_err=0.1),
            "compound": dict(noise=1.0, bias=1.0, g_err=0.1, eps_err=0.1), "compound+pump2%": dict(noise=1.0, bias=1.0, g_err=0.1, eps_err=0.1, fpump=0.02)}
    res = {}
    for name, kw in scen.items():
        for ctl in ["shed", "shedcap", "neon", "mpc"]:
            runs = [sim(p, ctl, seed=s, **kw) for s in range(3 if kw.get("noise") else 1)]
            res[f"{name}|{ctl}"] = dict(peak_max=max(r["peak"] for r in runs), fault_work=float(np.mean([r["fault_work"] for r in runs])),
                                        recovery_work=float(np.mean([r["recovery_work"] for r in runs])))
            print(name, ctl, res[f"{name}|{ctl}"], flush=True)
    # benchtop practicality (physics only, no cost): LN2 boil-off for the heat reaching the shroud
    h_LN2 = 199e3
    bench = dict(heat_to_shroud_nominal_W=1e3 + 23.632, heat_to_shroud_fault_W=1e3 * 0.66 + 472.65,
                 LN2_kg_per_h_nominal=(1e3 + 23.632) / h_LN2 * 3600, LN2_kg_per_h_fault=(660 + 472.65) / h_LN2 * 3600,
                 plate_side_m=np.sqrt(1.447), note="radiator plate ~1.2 m square: fits standard thermal-vacuum chambers >= 2 m")
    out = dict(experiment="E20", python=platform.python_version(), numpy=np.__version__, results=res, benchtop=bench)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E20_robust_control.json"), "w"), indent=1, default=float)
    print(bench)
