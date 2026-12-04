"""
CLAUDE-DNUM E06 — Human-engineering thermal audit.

  E06-A  NEON-CP01 Sec. 8 two-node 0.5 AU fault model: steady-state check of its initial
         condition, independent re-integration (Radau + DOP853, step halving), and a guard-design
         scan (load-shed fraction x backup conductance) for the 390 K criterion.
  E06-B  CP02 1 MW sizing arithmetic (collector / radiator area) from the stated inputs.

Run: python3 E06_thermal_audit.py      Output: DATA/E06_thermal_audit.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SIG = 5.670374419e-8

P = dict(C_e=1.8e6, C_r=1.2e6, P_nom=1.0e6, A_r=1447.0, S=1361.0 * 4.0, alpha=0.15)


def rhs_factory(guard, shed=0.72, G_backup=2.2e4, t_resp=30.0):
    def rhs(t, y):
        Te, Tr = y
        if 3600.0 <= t <= 4500.0:
            if guard and t >= 3600.0 + t_resp:
                Pe, G = shed * P["P_nom"], G_backup
            else:
                Pe, G = P["P_nom"], 1.4e4
            eps, Qs = 0.78, 0.40 * P["alpha"] * P["S"] * P["A_r"]
        else:
            Pe, G, eps, Qs = P["P_nom"], 3.5e4, 0.90, 0.02 * P["alpha"] * P["S"] * P["A_r"]
        Qt = G * (Te - Tr)
        Qr = eps * SIG * P["A_r"] * (Tr ** 4 - 3.0 ** 4)
        return [(Pe - Qt) / P["C_e"], (Qt + Qs - Qr) / P["C_r"]]
    return rhs


def steady(Pe, G, eps, Qs):
    Tr = brentq(lambda T: eps * SIG * P["A_r"] * (T ** 4 - 81) - Pe - Qs, 3.0, 2000.0)
    return Tr + Pe / G, Tr


def run(guard, y0, method="DOP853", max_step=1.0, **kw):
    t_eval = np.arange(0, 7201, 1.0)
    s = solve_ivp(rhs_factory(guard, **kw), [0, 7200], y0, method=method, max_step=max_step,
                  t_eval=t_eval, rtol=1e-9, atol=1e-9)
    Te = s.y[0]
    return dict(peak_Te=float(Te.max()), s_above_390=int(np.sum(Te > 390.0)),
                Te_at_3599=float(Te[3599]))


if __name__ == "__main__":
    out = dict(experiment="E06", python=platform.python_version(), numpy=np.__version__)
    Qs_nom = 0.02 * P["alpha"] * P["S"] * P["A_r"]
    Te0, Tr0 = steady(P["P_nom"], 3.5e4, 0.90, Qs_nom)
    out["neon_initial_condition"] = [380.5, 351.9]
    out["true_prefault_steady_state"] = [Te0, Tr0]
    out["fault_steady_state_no_guard"] = steady(P["P_nom"], 1.4e4, 0.78, 0.40 * P["alpha"] * P["S"] * P["A_r"])
    out["fault_steady_state_guard"] = steady(0.72 * P["P_nom"], 2.2e4, 0.78, 0.40 * P["alpha"] * P["S"] * P["A_r"])
    out["time_constants_s"] = dict(electronics_fault=P["C_e"] / 1.4e4,
                                   radiator=P["C_r"] / (4 * 0.78 * SIG * P["A_r"] * 389.0 ** 3))
    runs = {}
    for lab, y0 in [("neon_ic", [380.5, 351.9]), ("steady_ic", [Te0, Tr0])]:
        for g in [False, True]:
            for meth, ms in [("DOP853", 1.0), ("DOP853", 0.5), ("Radau", 1.0)]:
                runs[f"{lab}|guard={g}|{meth}|{ms}"] = run(g, y0, meth, ms)
    out["E06-A_runs"] = runs
    scan = []
    for shed in [0.72, 0.6, 0.5, 0.4, 0.3]:
        for Gb in [2.2e4, 3.5e4, 7.0e4]:
            r = run(True, [Te0, Tr0], shed=shed, G_backup=Gb)
            scan.append(dict(shed_fraction_kept=shed, G_backup=Gb, **r))
    out["E06-A_guard_scan"] = scan
    # CP02 sizing
    S1 = 1361.0
    out["E06-B"] = dict(
        collector_area_simple_m2=1e6 / (0.30 * 0.93 * S1),
        collector_area_stated_m2=2771.0,
        radiator_area_1MW_350K_eps09_m2=1e6 / (0.9 * SIG * 350 ** 4),
        radiator_area_1075kW_350K_m2=1e6 / 0.93 / (0.9 * SIG * 350 ** 4),
        radiator_area_stated_m2=1439.0,
        collector_area_half_AU_simple_m2=1e6 / (0.30 * 0.93 * 4 * S1),
        collector_area_half_AU_stated_m2=693.0)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E06_thermal_audit.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "E06-A_guard_scan"}, indent=1, default=float))
    for s in scan:
        print(s)
