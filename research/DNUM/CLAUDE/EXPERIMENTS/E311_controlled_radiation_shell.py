#!/usr/bin/env python3
"""E311 — actively controlled radiation-supported shell (extends E296). CP41, VO23 §3.

Pre-registered in CLAUDE/VALIDATION/CP41_preregistration.md (E311, H41-3); SI mapping fixed in
CP41_preregistration_addendum_E311.md before this file was executed.

Model (dimensionless, m_s = R0 = U0 = 1; labels: self-consistent within a Newtonian+radiation model,
artificial standard, gravity passive — gravity here is a constant core mass, it is not the channel):
    m R'' = U/R − 8πσR − g0/R² + 3J²/(2mR³) − bR'          (U/R = 4πR²·p, p = U/(3V))
    U'    = −(U/R)R' + Q − L                                 (adiabatic photon gas + injection − leak)
    E     = ½mR'² + 4πσR² + U + 3J²/(4mR²) − g0/R
    dE/dt = 4πR²σ' + Q − L − bR'²                          (exact; actuator work = ∫4πR²σ'dt)
Arms: (i) free decay, (ii) tension pumped at 2ω0, (iii) heat-driven (Rayleigh-phased injection, leak = cold
side), (iv) rotating free decay, (v) set-point tracking by injection + controlled leakage.
Output: DATA/E311_controlled_shell.json
"""
import json, time, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

OUT = "../../DATA/E311_controlled_shell.json"
G0 = 0.2


def make_arm(name):
    J2 = 0.0
    eps = 0.0
    b = 0.02
    if name == "iv_rotating":
        J2 = 0.2
    s0 = (1.0 - G0 + 1.5 * J2) / (8 * math.pi)          # equilibrium at R = 1, U = 1
    k = 2.0 + 8 * math.pi * s0 - 2 * G0 + 4.5 * J2       # −dF/dR on the adiabat
    w0 = math.sqrt(k)
    A = dict(name=name, J2=J2, s0=s0, w0=w0, b=b, eps=0.0, R0=1.0, V0=0.0, U0=1.0, ncyc=150)
    if name in ("i_free", "iv_rotating"):
        A["R0"] = 1.05
        A["sig"] = lambda t: (s0, 0.0)
        A["QL"] = lambda t, R, V, U: (0.0, 0.0)
    elif name == "ii_tension_pumped":
        h = 0.25
        A["R0"] = 1.001
        A["ncyc"] = 500
        A["sig"] = lambda t: (s0 * (1 + h * math.sin(2 * w0 * t)), s0 * h * 2 * w0 * math.cos(2 * w0 * t))
        A["QL"] = lambda t, R, V, U: (0.0, 0.0)
        A["h"] = h
    elif name == "iii_heat_driven":
        eps, kap, dl = 0.05, 0.9, 0.01
        A["eps"] = eps
        A["R0"] = 1.001
        A["ncyc"] = 500
        A["sig"] = lambda t: (s0, 0.0)
        A["QL"] = lambda t, R, V, U: (eps * (1 + kap * math.tanh(-(R - 1.0) / dl)), eps * U / R)
    elif name == "v_setpoint":
        # run 1 used u = Kp·e_R + Kd·e_V directly on the heating rate: since U' = u and force ∝ U, that puts the
        # pressure 90° behind the error (anti-damping) and the shell collapsed (log kept). Run 2: cascade control,
        # a target energy U_t from the PD error and u = Ku(U_t − U). Design fix, not a threshold change.
        eps, K1, K2, Ku, Aset, sm = 0.05, 2.0, 1.0, 5.0, 0.03, 1e-3
        A["eps"] = eps
        A["ncyc"] = 300
        A["Aset"] = Aset

        def QL(t, R, V, U):
            Ut = 1.0 + K1 * (1 + Aset * math.sin(w0 * t) - R) + K2 * (Aset * w0 * math.cos(w0 * t) - V)
            u = Ku * (Ut - U)
            r = math.sqrt(u * u + sm * sm)
            return (eps * U / R + 0.5 * (r + u), eps * U / R + 0.5 * (r - u))
        A["sig"] = lambda t: (s0, 0.0)
        A["QL"] = QL
    return A


def energy(A, t, R, V, U):
    s, _ = A["sig"](t)
    return 0.5 * V * V + 4 * math.pi * s * R * R + U + 0.75 * A["J2"] / R ** 2 - G0 / R


def run(A):
    b, J2 = A["b"], A["J2"]

    def f(t, y):
        R, V, U = y[0], y[1], y[2]
        s, sd = A["sig"](t)
        Q, L = A["QL"](t, R, V, U)
        acc = U / R - 8 * math.pi * s * R - G0 / R ** 2 + 1.5 * J2 / R ** 3 - b * V
        return [V, acc, -(U / R) * V + Q - L, 4 * math.pi * R * R * sd, b * V * V, Q, L]

    T = A["ncyc"] * 2 * math.pi / A["w0"]
    te = np.linspace(0, T, A["ncyc"] * 64 + 1)
    y0 = [A["R0"], A["V0"], A["U0"], 0, 0, 0, 0]
    sol = solve_ivp(f, (0, T), y0, method="DOP853", rtol=1e-12, atol=[1e-14] * 7, t_eval=te)
    assert sol.success, sol.message
    R, V, U, Wa, Wl, Qi, Li = sol.y
    E = np.array([energy(A, t, r, v, u) for t, r, v, u in zip(te, R, V, U)])
    resid = (E[-1] - E[0]) - (Wa[-1] + Qi[-1] - Li[-1] - Wl[-1])
    scale = max(abs(E[0]), abs(Wa[-1]), Qi[-1], Li[-1], Wl[-1], 1e-300)
    # steady window: last 20 drive cycles
    Tc = 2 * math.pi / A["w0"]
    amps = []
    for c in range(A["ncyc"] - 20, A["ncyc"]):
        m = (te >= c * Tc) & (te <= (c + 1) * Tc)
        amps.append(0.5 * (R[m].max() - R[m].min()))
    amps = np.array(amps)
    win = te >= (A["ncyc"] - 20) * Tc
    i0 = np.argmax(win)
    Pl = (Wl[-1] - Wl[i0]) / (te[-1] - te[i0])
    Pa = (Wa[-1] - Wa[i0]) / (te[-1] - te[i0])
    Qw = Qi[-1] - Qi[i0]
    Wlw = Wl[-1] - Wl[i0]
    Temp = (U / R ** 3) ** 0.25                              # T ∝ (U/V)^{1/4}, relative units
    Tw = Temp[i0:]
    res = dict(name=A["name"], w0=A["w0"], s0=A["s0"], J2=J2, b=b, eps=A["eps"], ncyc=A["ncyc"],
               E0=E[0], Eend=E[-1], W_act=Wa[-1], Q_in=Qi[-1], Leak=Li[-1], W_load=Wl[-1],
               resid=resid, resid_rel=abs(resid) / scale,
               amp_last20_mean=float(amps.mean()), amp_last20_spread=float((amps.max() - amps.min()) / (2 * amps.mean())),
               steady=bool(np.all(np.abs(amps / amps.mean() - 1) <= 0.05)),
               P_load_steady=Pl, P_act_steady=Pa, Q_window=Qw, W_load_window=Wlw,
               Tmax_over_Tmin_window=float(Tw.max() / Tw.min()))
    return res, (te, R)


def E_eq(A):
    """Minimum of E on the initial adiabat (U·R = const), V = 0, σ = σ0: the free-decay floor."""
    S = A["U0"] * A["R0"]
    g = lambda R: 4 * math.pi * A["s0"] * R * R + S / R + 0.75 * A["J2"] / R ** 2 - G0 / R
    r = minimize_scalar(g, bounds=(0.3, 3), method="bounded", options=dict(xatol=1e-13))
    return r.fun


def main():
    t0 = time.time()
    out = dict(experiment="E311", arms={})
    traces = {}
    for name in ["i_free", "iv_rotating", "ii_tension_pumped", "iii_heat_driven", "v_setpoint"]:
        A = make_arm(name)
        r, tr = run(A)
        r["E_eq"] = E_eq(A)
        r["stored_initial"] = r["E0"] - r["E_eq"]
        out["arms"][name] = r
        traces[name] = tr
        print(name, {k: r[k] for k in ("resid_rel", "W_load", "W_act", "Q_in", "amp_last20_mean", "steady", "P_load_steady")}, flush=True)
    a = out["arms"]
    E311a = all(r["resid_rel"] < 1e-9 for r in a.values())
    b1 = a["i_free"]["W_load"] <= a["i_free"]["stored_initial"] * (1 + 1e-9)
    b4 = a["iv_rotating"]["W_load"] <= a["iv_rotating"]["stored_initial"] * (1 + 1e-9)
    b2 = a["ii_tension_pumped"]["W_load"] <= a["ii_tension_pumped"]["W_act"] + a["ii_tension_pumped"]["stored_initial"] + 1e-9
    E311b = b1 and b4 and b2
    h = a["iii_heat_driven"]
    carnot = 1 - 1 / h["Tmax_over_Tmin_window"]
    eta = h["W_load_window"] / h["Q_window"]
    E311c = eta <= carnot
    E311d = all(a[k]["steady"] and a[k]["P_load_steady"] > 0 for k in ("ii_tension_pumped", "iii_heat_driven", "v_setpoint"))
    out.update(E311a=E311a, E311b=E311b, E311b_parts=dict(i=b1, iv=b4, ii=b2),
               E311c=E311c, heat_eta=eta, heat_carnot=carnot, heat_fraction_of_carnot=eta / carnot, E311d=E311d)

    # ---- E311e: SI mapping (addendum): P/m = P̂ (p/Σ)^{3/2} R^{1/2}, amplitude clipped to δR/R ≤ 0.01
    a_rad = 7.5657e-16
    best = None
    for k in ("ii_tension_pumped", "iii_heat_driven", "v_setpoint"):
        r = a[k]
        A_ = r["amp_last20_mean"]
        Phat = r["P_load_steady"] * min(1.0, (0.01 / A_) ** 2)
        r["Phat_clipped"] = Phat
        if best is None or Phat > best[1]:
            best = (k, Phat, r["w0"])

    def PSI(T, Sig, R, Phat=best[1]):
        p = a_rad * T ** 4 / 3
        return Phat * (p / Sig) ** 1.5 * math.sqrt(R)
    verdict_val = PSI(2000.0, 1.6e-3, 1.0)
    grid = {f"T={T:g},Sigma={S:g},R={R:g}": PSI(T, S, R) for T in (2000.0, 6.5e4)
            for S in (7.6e-7, 1.6e-3, 0.1) for R in (0.1, 1.0, 100.0)}
    # elastic-stiffness sensitivity (not in the model, not the verdict): ω_el = sqrt(2E/(ρ(1−ν)))/R
    Ecf, rho, nu = 230e9, 1600.0, 0.3
    p2k = a_rad * 2000.0 ** 4 / 3
    tau = math.sqrt(1.6e-3 * 1.0 / p2k)                      # τ = R/sqrt(pR/Σ) at R = 1 m
    w_model = best[2] / tau
    w_el = math.sqrt(2 * Ecf / (rho * (1 - nu))) / 1.0
    out["E311e"] = dict(best_arm=best[0], Phat=best[1], P_per_kg_verdict_T2000_Sig1p6em3_R1=verdict_val,
                        E311e_pred_lt_1Wkg=verdict_val < 1.0, grid=grid, p_2000K_Pa=p2k,
                        elastic_sensitivity=dict(omega_model_si=w_model, omega_elastic_si=w_el,
                                                 P_per_kg_if_elastic=verdict_val * w_el / w_model,
                                                 note="labelled sensitivity; elastic breathing mode not in registered model"))
    # ---- E311f: Birkhoff (trivial: exterior mass constant in the spherical model) + redshift of leaked power
    out["E311f"] = dict(birkhoff="spherical pulsation: exterior Schwarzschild mass constant; no GW (C2)",
                        L_inf_over_L_local={f"2M/R={x}": 1 - x for x in (0.1, 0.3, 0.5)},
                        note="no GR dynamical integration performed in E311; quasi-static redshift only")
    out["H41_3"] = bool(E311a and E311b and E311c and E311d and verdict_val < 1.0)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(OUT, "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ("arms",)}, indent=1, default=float))
    np.savez_compressed("../../DATA/E311_traces.npz", **{k + "_t": v[0] for k, v in traces.items()},
                        **{k + "_R": v[1] for k, v in traces.items()})


if __name__ == "__main__":
    main()
