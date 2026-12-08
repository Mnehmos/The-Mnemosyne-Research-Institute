"""
CLAUDE-DNUM E310 — near-field (Newtonian) gravitational resonator and the tidal engine (artificial track; C4).
Registered in CLAUDE/VALIDATION/CP41_preregistration.md (commit 7612cb2).
Driver: mass m held by an actuator on a prescribed path x_d(t) = A sin ωt at the load's resonance.
Load: mass m on a spring k = mω² with damper b = mω/Q, at rest separation d; coupling is Newtonian gravity only, F = Gm²/(d + x_l − x_d)².
Accounting: actuator work W_act = ∫ F_grav·ẋ_d dt (force the actuator must supply against gravity); load dissipation W_load = ∫ b ẋ_l² dt;
mechanical energy of the load E_l = ½mẋ_l² + ½k x_l²; gravitational energy U = −Gm²/(d + x_l − x_d).  W_act = ΔE_l + ΔU + W_load.
E310a closes to 1e-10 relative; E310b load power ∝ d⁻⁶ and ∝ A²; E310c electrostatic comparison; E310d tidal engine (Earth's spin).
Output: DATA/E310_resonator.json
Run 1 (kept as DATA/E310_resonator_run1_INVALID_integrator_cancellation.json) integrated F·ẋ_d whole; the large conservative part
cancelled to ~1e-4 relative. Run 2 integrates F0·ẋ_d (load at rest) exactly and only (F − F0)·ẋ_d numerically. Same registered threshold.
"""
import json, os, math, time
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.6743e-11; KE = 8.9875517923e9


def run(m=1000.0, d=5.0, A=0.1, omega=1.0, Q=100.0, coupling="grav", q=1e-6, cycles=3000):
    k = m * omega**2; b = m * omega / Q; C = G * m * m if coupling == "grav" else -KE * q * q    # attractive gravity; repulsive like charges
    def rhs(t, y):
        x, v, Wa, Wl = y
        xd = A * math.sin(omega * t); vd = A * omega * math.cos(omega * t); s = d + x - xd
        F = -C / s**2                                     # force on the load along +x (toward the driver for gravity)
        F0 = -C / (d - xd)**2                             # force with the load at rest: its actuator work is integrated exactly below
        return [v, (F - k * x - b * v) / m, -(F - F0) * vd, b * v * v]
    T = cycles * 2 * math.pi / omega
    sol = solve_ivp(rhs, (0, T), [0, 0, 0, 0], method="DOP853", rtol=1e-13, atol=1e-22, dense_output=True)
    x, v, Wa, Wl = sol.y[:, -1]
    xd = A * math.sin(omega * T); s = d + x - xd; s0 = d
    U = -C / s; U0 = -C / s0; El = 0.5 * m * v * v + 0.5 * k * x * x
    # force on the driver is −F (Newton's third law); the actuator holding the prescribed path delivers power P_act = −(−F)·v_d·(−1)…
    # derived directly: d/dt U(s) = (C/s²)(ẋ − ẋ_d) = −F·ẋ + F·ẋ_d  ⇒  d(E_l + U)/dt = F·ẋ_d − bẋ²; the actuator's work is ∫F·ẋ_d dt = −Wa.
    W_act = -Wa + (-C) * (1 / (d - xd) - 1 / d)       # run 2: ∫F0·ẋ_d dt = −C[1/(d − x_d(T)) − 1/d] exactly (run 1 integrated F·ẋ_d whole)
    resid = W_act - (El + (U - U0) + Wl)
    # steady-state load power: average over the last 200 cycles
    ts = np.linspace(T - 200 * 2 * math.pi / omega, T, 20001); vv = sol.sol(ts)[1]
    P_load = float(np.mean(b * vv * vv))
    dF = 2 * abs(C) * A / d**3; P_pred = dF**2 / (2 * b)
    return dict(m=m, d=d, A=A, omega=omega, Q=Q, coupling=coupling, W_act=W_act, dE_load=El, dU=U - U0, W_load=Wl, resid=resid,
                resid_rel=abs(resid) / max(abs(W_act), abs(Wl), 1e-300), P_load=P_load, P_pred_C4=P_pred, ratio_to_C4=P_load / P_pred)


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E310")
    base = run(); out["base"] = base; print(base, flush=True)
    ds = [5.0, 7.0, 10.0, 14.0, 20.0]; dr = [run(d=d) for d in ds]
    As = [0.025, 0.05, 0.1, 0.2]; ar = [run(A=A) for A in As]
    out["d_scan"] = dr; out["A_scan"] = ar
    sd = np.polyfit(np.log(ds), np.log([r["P_load"] for r in dr]), 1)[0]; sa = np.polyfit(np.log(As), np.log([r["P_load"] for r in ar]), 1)[0]
    out["slope_d"] = float(sd); out["slope_A"] = float(sa)
    allr = [base] + dr + ar
    out["E310a_max_resid_rel"] = max(r["resid_rel"] for r in allr); out["E310a"] = bool(out["E310a_max_resid_rel"] < 1e-10)
    out["E310b"] = bool(abs(sd + 6) < 0.3 and abs(sa - 2) < 0.1 and all(abs(r["ratio_to_C4"] - 1) < 0.1 for r in allr))
    # E310c electrostatic comparison, 1 μC on each 1000 kg mass and on 1 kg masses (analytic ratio, simulated for 1000 kg)
    em = run(coupling="em"); out["E310c_em_1000kg"] = em; out["E310c_ratio_1000kg"] = em["P_load"] / base["P_load"]
    out["E310c_ratio_1kg_analytic"] = (KE * 1e-12 / (G * 1.0))**2
    # E310d tidal engine: Earth's spin as reservoir (recalled I, Ω, dissipation)
    I = 8.04e37; Om = 7.2921159e-5; P = 3.7e12; Erot = 0.5 * I * Om**2; Omdot = -P / (I * Om)
    dLOD = 2 * math.pi * (-Omdot) / Om**2 * 3.15576e9
    out["E310d"] = dict(E_rot_J=Erot, dissipation_W=P, spin_down_e_folding_s=Erot / P, dLOD_ms_per_century=dLOD * 1e3,
                       recalled_observed_tidal_ms_per_century=2.3, rel=abs(dLOD * 1e3 / 2.3 - 1), note="upper bound: all 3.7 TW charged to the spin; part is lunar-orbit work")
    out["H41_6"] = bool(out["E310a"] and out["E310b"]); out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E310_resonator.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}, indent=1)); print(out["E310d"])
