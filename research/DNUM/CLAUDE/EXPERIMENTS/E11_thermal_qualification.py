"""
CLAUDE-DNUM E11 — 0.5 AU thermal demonstrator qualification (Directive 04 item 9; tests NEON CP02 sec. 6).

Model: NEON-CP01 two-node lumped model (identical parameters to E06), run event-aware:
the integration is split exactly at the fault start (3600 s), guard actuation (3600 s + t_resp)
and fault end (4500 s), so no switching time depends on the step size.
Energy closure: C_e dTe + C_r dTr is checked against the time integral of P_e + Q_sol - Q_rad.

  E11-A  Exact steady state; baseline peaks; energy-closure residuals.
  E11-B  Exact thresholds for Te_peak <= 390 K: largest retained load at fixed backup conductance,
         smallest conductance at fixed retained load, largest tolerable response delay.
         NEON CP02 claims: retained load <= 0.58 at G = 2.2e4 W/K; G >= 4.2e4 W/K at 0.95 load.
  E11-C  Matched-workload comparison of control strategies during the 15-min fault:
         fixed shed, conductance boost, and an ideal thermostat (P_e = G (T_lim - T_r) once Te hits T_lim).
  E11-D  Parameter sensitivities of the guarded peak (ground-test specification).

Run: python3 E11_thermal_qualification.py      Output: DATA/E11_thermal_qualification.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SIG = 5.670374419e-8
BASE = dict(C_e=1.8e6, C_r=1.2e6, P_nom=1.0e6, A_r=1447.0, S=1361.0 * 4.0, alpha=0.15,
            G_nom=3.5e4, G_fault=1.4e4, eps_nom=0.90, eps_fault=0.78, leak_nom=0.02, leak_fault=0.40,
            t_fault=3600.0, t_end_fault=4500.0, t_end=7200.0, T_lim=390.0)


def steady(p):
    Qs = p["leak_nom"] * p["alpha"] * p["S"] * p["A_r"]
    Tr = brentq(lambda T: p["eps_nom"] * SIG * p["A_r"] * (T ** 4 - 81) - p["P_nom"] - Qs, 3.0, 2000.0)
    return Tr + p["P_nom"] / p["G_nom"], Tr


def simulate(p, keep=1.0, G_b=None, t_resp=30.0, thermostat=False, guard=True, capped_recovery=False):
    """Returns peak Te, seconds above T_lim, useful work during fault (J), energy residual (relative)."""
    Te0, Tr0 = steady(p)
    G_b = p["G_fault"] if G_b is None else G_b
    tf, ta, te = p["t_fault"], p["t_fault"] + t_resp, p["t_end_fault"]
    phases = [(0.0, tf, "nom"), (tf, min(ta, te), "fault_unguarded"), (min(ta, te), te, "fault_guarded" if guard else "fault_unguarded"),
              (te, p["t_end"], "recovery")]
    y = np.array([Te0, Tr0])
    ts, Tes, work, Ein, U0 = [], [], 0.0, 0.0, p["C_e"] * Te0 + p["C_r"] * Tr0

    def coeffs(ph):
        if ph in ("nom", "recovery"):
            return p["P_nom"], p["G_nom"], p["eps_nom"], p["leak_nom"]
        if ph == "fault_unguarded":
            return p["P_nom"], p["G_fault"], p["eps_fault"], p["leak_fault"]
        return keep * p["P_nom"], G_b, p["eps_fault"], p["leak_fault"]

    for (t0, t1, ph) in phases:
        if t1 <= t0:
            continue
        P0, G, eps, leak = coeffs(ph)
        Qs = leak * p["alpha"] * p["S"] * p["A_r"]
        thermo = (thermostat and ph == "fault_guarded") or (capped_recovery and ph == "recovery")
        if thermo:
            P0 = p["P_nom"]
        TL = p["T_lim"]

        def rhs_free(t, z):
            Te, Tr, _, _ = z
            Qt = G * (Te - Tr)
            Qr = eps * SIG * p["A_r"] * (Tr ** 4 - 81.0)
            return [(P0 - Qt) / p["C_e"], (Qt + Qs - Qr) / p["C_r"], P0, P0 + Qs - Qr]

        def rhs_clamped(t, z):
            # ideal thermostat holding Te = T_lim: P_e = G (T_lim - Tr), clipped to [0, P_nom]
            _, Tr, _, _ = z
            Pe = min(max(G * (TL - Tr), 0.0), p["P_nom"])
            Qr = eps * SIG * p["A_r"] * (Tr ** 4 - 81.0)
            return [0.0, (Pe + Qs - Qr) / p["C_r"], Pe, Pe + Qs - Qr]

        def hit_limit(t, z):
            return z[0] - TL
        hit_limit.terminal, hit_limit.direction = True, 1

        def rhs_cool(t, z):
            # thermostat started above the limit: shed all load until Te falls back to T_lim
            Te, Tr, _, _ = z
            Qt = G * (Te - Tr)
            Qr = eps * SIG * p["A_r"] * (Tr ** 4 - 81.0)
            return [(0.0 - Qt) / p["C_e"], (Qt + Qs - Qr) / p["C_r"], 0.0, Qs - Qr]

        def back_to_limit(t, z):
            return z[0] - TL
        back_to_limit.terminal, back_to_limit.direction = True, -1

        def release(t, z):
            return G * (TL - z[1]) - p["P_nom"]
        release.terminal, release.direction = True, 1

        tcur, z = t0, [y[0], y[1], 0.0, 0.0]
        mode = "free"
        if thermo and y[0] > TL + 1e-6:
            mode = "cool"
        elif thermo and abs(y[0] - TL) <= 1e-6 and G * (TL - y[1]) < p["P_nom"]:
            mode, z[0] = "clamped", TL
        while tcur < t1 - 1e-9:
            f, ev = {"clamped": (rhs_clamped, [release]), "cool": (rhs_cool, [back_to_limit]),
                     "free": (rhs_free, [hit_limit] if thermo else [])}[mode]
            sol = solve_ivp(f, [tcur, t1], z, method="LSODA", rtol=1e-10, atol=1e-8, max_step=5.0,
                            events=ev or None, dense_output=True)
            grid = np.arange(np.ceil(tcur), sol.t[-1], 1.0)
            if grid.size:
                ts.append(grid); Tes.append(sol.sol(grid)[0])
            z = list(sol.y[:, -1]); tcur = sol.t[-1]
            if sol.status == 1:          # event: switch mode
                mode = "free" if mode == "clamped" else "clamped"
                if mode == "clamped":
                    z[0] = TL                # event located at Te = T_lim to solver tolerance
        if ph.startswith("fault"):
            work += z[2]
        Ein += z[3]
        y = np.array(z[:2])
    Te = np.concatenate(Tes); tt = np.concatenate(ts)
    inf = (tt >= p["t_fault"]) & (tt <= p["t_end_fault"])
    U1 = p["C_e"] * y[0] + p["C_r"] * y[1]
    return dict(peak_Te=float(Te.max()), peak_time_s=float(tt[np.argmax(Te)]), peak_Te_during_fault=float(Te[inf].max()),
                peak_Te_after_fault=float(Te[tt > p["t_end_fault"]].max()), s_above=int(np.sum(Te > p["T_lim"])), fault_work_J=float(work),
                fault_work_fraction=float(work / (p["P_nom"] * (p["t_end_fault"] - p["t_fault"]))),
                energy_residual_rel=float(abs((U1 - U0) - Ein) / max(abs(Ein), 1.0)), final=[float(y[0]), float(y[1])])


def threshold(fun, lo, hi):
    """Root of fun(x) = peak - T_lim in [lo, hi] (fun monotone)."""
    flo, fhi = fun(lo), fun(hi)
    if np.sign(flo) == np.sign(fhi):
        return None
    return float(brentq(fun, lo, hi, xtol=1e-6))


if __name__ == "__main__":
    p = BASE
    out = dict(experiment="E11", python=platform.python_version(), numpy=np.__version__, params=p)
    out["steady_state"] = steady(p)
    out["E11-A"] = {
        "unguarded": simulate(p, guard=False),
        "NEON_CP01_guard_keep0.72_G2.2e4_t30": simulate(p, keep=0.72, G_b=2.2e4),
        "NEON_CP02_keep0.58_G2.2e4_t30": simulate(p, keep=0.58, G_b=2.2e4),
        "NEON_CP02_keep0.95_G4.2e4_t30": simulate(p, keep=0.95, G_b=4.2e4),
    }
    for k, v in out["E11-A"].items():
        print(k, v, flush=True)
    L = p["T_lim"]
    B = {}
    for Gb in [1.4e4, 2.2e4, 3.5e4, 7.0e4]:
        for tr in [0.0, 30.0]:
            B[f"max_keep|G={Gb:.1e}|t={tr:.0f}"] = threshold(lambda k: simulate(p, keep=k, G_b=Gb, t_resp=tr)["peak_Te"] - L, 0.01, 1.0)
    for keep in [0.58, 0.72, 0.95, 1.0]:
        for tr in [0.0, 30.0]:
            B[f"min_G|keep={keep}|t={tr:.0f}"] = threshold(lambda g: simulate(p, keep=keep, G_b=g, t_resp=tr)["peak_Te"] - L, 1.4e4, 1e7)
    for keep in [0.95, 1.0]:
        B[f"min_G_fault_only|keep={keep}|t=30"] = threshold(
            lambda g: simulate(p, keep=keep, G_b=g)["peak_Te_during_fault"] - L, 1.4e4, 1e7)
    for keep, Gb in [(0.58, 2.2e4), (0.5, 2.2e4), (0.95, 7e4), (0.72, 3.5e4)]:
        B[f"max_t_resp_s|keep={keep}|G={Gb:.1e}"] = threshold(lambda t: simulate(p, keep=keep, G_b=Gb, t_resp=t)["peak_Te"] - L, 0.0, 899.0)
    out["E11-B"] = B
    for k, v in B.items():
        print(k, v, flush=True)
    C = {}
    kmax = B["max_keep|G=2.2e+04|t=30"]
    C["fixed_shed_at_threshold_G2.2e4"] = dict(keep=kmax, **simulate(p, keep=kmax * 0.999, G_b=2.2e4))
    gmin = B["min_G|keep=1.0|t=30"]
    for keep, Gb in [(0.95, 1e6), (0.95, 7e4), (0.72, 3.5e4)]:
        C[f"keep{keep}_G{Gb:.1e}_capped_recovery"] = simulate(p, keep=keep, G_b=Gb, capped_recovery=True)
        C[f"keep{keep}_G{Gb:.1e}_capped_recovery+thermostat"] = simulate(p, keep=keep, G_b=Gb, capped_recovery=True, thermostat=True)
    C["conductance_boost_keep1.0"] = dict(G_b=gmin, **simulate(p, keep=1.0, G_b=gmin * 1.001 if gmin else 7e4))
    for Gb in [1.4e4, 2.2e4, 3.5e4]:
        C[f"ideal_thermostat_G{Gb:.1e}_t30"] = simulate(p, G_b=Gb, thermostat=True)
    out["E11-C"] = C
    for k, v in C.items():
        print(k, v, flush=True)
    # sensitivities around the NEON CP01 guard design (keep 0.72, G_b 2.2e4, t 30 s)
    ref = simulate(p, keep=0.72, G_b=2.2e4)["peak_Te"]
    sens = {}
    for name, rel in [("C_e", 0.1), ("C_r", 0.1), ("G_fault", 0.1), ("eps_fault", 0.05), ("leak_fault", 0.1), ("A_r", 0.05)]:
        q = dict(p); q[name] = p[name] * (1 + rel)
        sens[f"dPeak_per_10pct_{name}"] = (simulate(q, keep=0.72, G_b=2.2e4)["peak_Te"] - ref) * (0.1 / rel)
    sens["dPeak_per_10s_response"] = simulate(p, keep=0.72, G_b=2.2e4, t_resp=40.0)["peak_Te"] - ref
    out["E11-D"] = dict(reference_peak=ref, **sens)
    print(out["E11-D"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E11_thermal_qualification.json"), "w"), indent=1, default=float)
    print("done")
