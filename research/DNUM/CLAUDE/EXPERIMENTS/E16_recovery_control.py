"""
CLAUDE-DNUM E16 — benchmark of NEON CP03 sec. 8.1 recovery law vs the CP02 thermostat, and the sec. 8.2
1:1000 benchtop similarity (tests NEON CP03 sec. 8).

Plant: the E11 two-node model (same BASE parameters).  Fault 3600-4500 s; guard acts at 3600 + 30 s.
Before the guard acts the plant runs P_nom with the degraded G_fault = 1.4e4 W/K (as in E11).
Controllers act from the guard time to t_end (fault AND recovery), sampled at 1 Hz (zero-order hold):
  NEON:       P = clip( G_hat (T_set - T_r_meas) + k_p (T_set - T_e_meas), 0, P_nom ),  T_set = 390 - margin
  CP02 ideal: k_p -> infinity, margin 0, exact G and exact temperatures (event-driven E11 result, for reference)
G = 2.2e4 W/K during the fault (backup loop), 3.5e4 W/K in recovery (NEON's 'matched hardware').
Sensor noise: Gaussian, independent on both channels each sample. G_hat = G (1 + g_err).
Integrator: classical RK4, dt = 0.05 s.  Validated against E11 (event-driven LSODA) for the ideal case.
Metrics: true peak Te, seconds above 390 K, fault-window work fraction, recovery work fraction (4500-7200 s).
Benchtop: verifies exact similarity under the x1e-3 scaling and the effect of a 77 K LN2 shroud vs 3 K sky.
Output: DATA/E16_recovery_control.json
"""
import json, os, platform, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from E11_thermal_qualification import BASE, steady, simulate, SIG

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def run(p, margin=0.0, kp=2e5, noise=0.0, g_err=0.0, t_resp=30.0, dt=0.05, seed=0, T_sink4=81.0, scale=1.0,
        ideal=False):
    rng = np.random.default_rng(seed)
    Te, Tr = steady(p)
    tf, ta, te, tend = p["t_fault"], p["t_fault"] + t_resp, p["t_end_fault"], p["t_end"]
    Tset = p["T_lim"] - margin
    n = int(round(tend / dt))
    peak, above, Wf, Wr, Pcmd = Te, 0.0, 0.0, 0.0, p["P_nom"]
    for i in range(n):
        t = i * dt
        if t < tf:
            G, eps, leak, mode = p["G_nom"], p["eps_nom"], p["leak_nom"], "nom"
        elif t < ta:
            G, eps, leak, mode = p["G_fault"], p["eps_fault"], p["leak_fault"], "unguarded"
        elif t < te:
            G, eps, leak, mode = 2.2e4, p["eps_fault"], p["leak_fault"], "ctl"
        else:
            G, eps, leak, mode = p["G_nom"], p["eps_nom"], p["leak_nom"], "ctl"
        Qs = leak * p["alpha"] * p["S"] * p["A_r"] * scale
        if mode == "ctl":
            if ideal or abs(t / 1.0 - round(t / 1.0)) < dt / 2:      # 1 Hz sampling (ideal: continuous, exact)
                ne, nr = (0.0, 0.0) if ideal else rng.normal(0, noise, 2)
                Ghat = G * (1 + g_err) * scale
                Pcmd = Ghat * (Tset - (Tr + nr)) + kp * scale * (Tset - (Te + ne))
                Pcmd = min(max(Pcmd, 0.0), p["P_nom"] * scale)
            P = Pcmd
        else:
            P = p["P_nom"] * scale

        def f(y):
            a, b = y
            Qt = G * scale * (a - b)
            return np.array([(P - Qt) / (p["C_e"] * scale),
                             (Qt + Qs - eps * SIG * p["A_r"] * scale * (b ** 4 - T_sink4)) / (p["C_r"] * scale)])
        y = np.array([Te, Tr])
        k1 = f(y); k2 = f(y + dt / 2 * k1); k3 = f(y + dt / 2 * k2); k4 = f(y + dt * k3)
        Te, Tr = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if tf <= t < te:
            Wf += P * dt
        elif t >= te:
            Wr += P * dt
        peak = max(peak, Te); above += dt * (Te > p["T_lim"] + 0.05)
    S = scale * p["P_nom"]
    return dict(peak_Te=peak, s_above=above, fault_work_fraction=Wf / (S * (te - tf)),
                recovery_work_fraction=Wr / (S * (tend - te)))


if __name__ == "__main__":
    p = BASE
    out = dict(experiment="E16", python=platform.python_version(), numpy=np.__version__)
    ref = simulate(p, G_b=2.2e4, thermostat=True, capped_recovery=True)       # E11 event-driven, CP02 thermostat+cap
    out["E11_reference_thermostat_cap_G2.2e4"] = ref
    out["rk4_ideal_kp_large"] = run(p, kp=1e8, ideal=True, dt=0.01)
    print("ref", ref, "\nrk4", out["rk4_ideal_kp_large"], flush=True)
    rows = []
    for margin in [0.0, 1.0, 2.0, 5.0]:
        for kp in [2e4, 2e5, 2e6]:
            for noise in [0.0, 0.5, 1.0]:
                for g_err in [0.0, -0.1, 0.1]:
                    pk, sa, wf, wr = [], [], [], []
                    for s in range(3 if noise > 0 else 1):
                        r = run(p, margin=margin, kp=kp, noise=noise, g_err=g_err, seed=s, dt=0.1)
                        pk.append(r["peak_Te"]); sa.append(r["s_above"]); wf.append(r["fault_work_fraction"]); wr.append(r["recovery_work_fraction"])
                    row = dict(margin=margin, kp=kp, noise=noise, g_err=g_err, peak_max=max(pk), s_above_max=max(sa),
                               fault_work=float(np.mean(wf)), recovery_work=float(np.mean(wr)))
                    rows.append(row); print(row, flush=True)
    out["grid"] = rows
    # benchtop similarity: x1e-3 everything; 3 K sky vs 77 K LN2 shroud
    flight = run(p, margin=2.0, kp=2e5, noise=0.0)
    bench = run(p, margin=2.0, kp=2e5, noise=0.0, scale=1e-3)
    bench77 = run(p, margin=2.0, kp=2e5, noise=0.0, scale=1e-3, T_sink4=77.0 ** 4)
    unc77 = run(p, margin=0.0, kp=1e8, ideal=True, T_sink4=77.0 ** 4)
    out["benchtop"] = dict(flight=flight, bench_3K=bench, bench_77K_shroud=bench77, ideal_77K=unc77,
                           tau_e_s=p["C_e"] / p["G_nom"],
                           tau_r_rad_s=p["C_r"] / (4 * p["eps_nom"] * SIG * p["A_r"] * steady(p)[1] ** 3),
                           leak_nom_W=p["leak_nom"] * p["alpha"] * p["S"] * p["A_r"],
                           leak_fault_W=p["leak_fault"] * p["alpha"] * p["S"] * p["A_r"],
                           model_G_fault_degraded=p["G_fault"], model_G_backup=2.2e4)
    print(out["benchtop"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E16_recovery_control.json"), "w"), indent=1, default=float)
    print("done")


def steady_fault_bound(p, G=2.2e4, T_lim=None):
    """Quasi-steady thermostat power during the fault: Te = T_lim, G (T_lim - Tr) + Qs = eps sigma A (Tr^4 - 81)."""
    from scipy.optimize import brentq
    TL = p["T_lim"] if T_lim is None else T_lim
    Qs = p["leak_fault"] * p["alpha"] * p["S"] * p["A_r"]
    Tr = brentq(lambda T: G * (TL - T) + Qs - p["eps_fault"] * SIG * p["A_r"] * (T ** 4 - 81.0), 3.0, TL)
    return dict(Tr=Tr, P_over_Pnom=G * (TL - Tr) / p["P_nom"])


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "bound":
    pass
