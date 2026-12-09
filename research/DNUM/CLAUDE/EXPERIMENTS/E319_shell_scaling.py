#!/usr/bin/env python3
"""E319 — radiation-shell scaling, load coupling, working-fluid comparison and wall-limited ceiling (CP42, VO24 §6;
H42-6; constraint D4; includes adopted E317 material shell).

Model: E311's heat-driven arm (iii), re-implemented directly in SI and generalised to an adiabatic index γ
(γ = 4/3 photon gas, γ = 5/3 monatomic ideal gas):
    m R'' = 4πR²p − 8πσ0 R − g_c/R² − b R',   p = (γ−1)U/V,  V = 4πR³/3,  m = 4πR0²Σ
    U'    = −p·4πR²R' + Q − L,   Q = ε U0 ω0 [1 + κ tanh(−(R−R0)/(δ R0))],   L = ε ω0 U
σ0 and g_c are fixed by equilibrium at (R0, p0) with gravity carrying a fraction f_g = 0.2 of the pressure force (as
E311's G0). Drive parameters are dimensionless (ε, κ, δ, b̂ = b/(mω0)); E311 values ε = 0.05, κ = 0.9, δ = 0.01,
b̂ = 0.02. Load power P = ⟨bR'²⟩; efficiency η = P/⟨Q⟩. Recalled material/system data are labelled.
Output DATA/E319_shell_scaling.json
"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp

A_RAD, SB, KB = 7.5657e-16, 5.670374e-8, 1.380649e-23
EPS, KAP, DL, FG = 0.05, 0.9, 0.01, 0.2


def setup(p0, Sig, R0, gamma, bh):
    m = 4 * math.pi * R0 ** 2 * Sig
    P0 = 4 * math.pi * R0 ** 2 * p0
    gc = FG * P0 * R0 ** 2
    s0 = (P0 - gc / R0 ** 2) / (8 * math.pi * R0)
    k = ((3 * gamma - 1) * P0 - 3 * gc / R0 ** 2) / R0
    w0 = math.sqrt(k / m)
    U0 = p0 * (4 * math.pi * R0 ** 3 / 3) / (gamma - 1)
    return dict(m=m, gc=gc, s0=s0, w0=w0, U0=U0, b=bh * m * w0, gamma=gamma, R0=R0, p0=p0, Sig=Sig)


def run(p0, Sig, R0, gamma=4 / 3, bh=0.02, ncyc=500, tail=100, eps=EPS):
    S = setup(p0, Sig, R0, gamma, bh)
    m, gc, s0, w0, U0, b = S["m"], S["gc"], S["s0"], S["w0"], S["U0"], S["b"]

    def Q(R):
        return eps * U0 * w0 * (1 + KAP * math.tanh(-(R - R0) / (DL * R0)))

    def rhs(t, y):
        R, V, U, W, H = y
        p = (gamma - 1) * U / (4 * math.pi * R ** 3 / 3)
        F = 4 * math.pi * R ** 2 * p - 8 * math.pi * s0 * R - gc / R ** 2 - b * V
        q = Q(R)
        return [V, F / m, -p * 4 * math.pi * R ** 2 * V + q - eps * w0 * U, b * V * V, q]

    T = 2 * math.pi / w0
    y0 = [1.001 * R0, 0.0, U0, 0.0, 0.0]
    atol = [1e-12 * R0, 1e-12 * R0 * w0, 1e-12 * U0, 1e-12 * m * (R0 * w0) ** 2, 1e-12 * U0]
    s1 = solve_ivp(rhs, (0, (ncyc - tail) * T), y0, method="DOP853", rtol=1e-10, atol=atol)
    t_eval = np.linspace((ncyc - tail) * T, ncyc * T, 40 * tail + 1)
    s2 = solve_ivp(rhs, t_eval[[0, -1]], s1.y[:, -1], method="DOP853", rtol=1e-10, atol=atol, t_eval=t_eval)
    R = s2.y[0]
    Pl = (s2.y[3, -1] - s2.y[3, 0]) / (tail * T)
    Qm = (s2.y[4, -1] - s2.y[4, 0]) / (tail * T)
    amp = (R.max() - R.min()) / (2 * R0)
    return dict(p0=p0, Sigma=Sig, R0=R0, gamma=gamma, bhat=bh, w0=w0, amp=amp, P_load_W=Pl, Q_mean_W=Qm, eta=Pl / Qm,
                P_per_m=Pl / m, Phat=Pl / (m * w0 ** 3 * R0 ** 2), ok=bool(s1.success and s2.success))


def E319a():
    combos = [(2000, 1.6e-3, 1.0), (8000, 1.6e-3, 1.0), (2000, 1.6e-2, 1.0), (2000, 1.6e-3, 100.0)]
    rows = [run(A_RAD * T ** 4 / 3, S, R) for T, S, R in combos]
    X = np.array([[1, math.log(r["p0"]), math.log(r["Sigma"]), math.log(r["R0"])] for r in rows])
    y = np.array([math.log(r["P_per_m"]) for r in rows])
    coef = np.linalg.solve(X, y)
    ex = dict(p=coef[1], Sigma=coef[2], R=coef[3])
    ok = bool(abs(ex["p"] - 1.5) < 0.05 and abs(ex["Sigma"] + 1.5) < 0.05 and abs(ex["R"] - 0.5) < 0.05)
    return dict(rows=rows, exponents=ex, Phat_spread=float(np.ptp([r["Phat"] for r in rows])), E319a=ok)


def E319b():
    rows = [run(1.0, 1.0, 1.0, bh=bh) for bh in np.geomspace(0.002, 0.2, 9)]
    P = [r["Phat"] for r in rows]
    i = int(np.argmax(P))
    small = [r for r in rows if r["amp"] <= 0.01]
    return dict(rows=rows, argmax_bhat=rows[i]["bhat"], interior=bool(0 < i < len(rows) - 1), E319b=bool(0 < i < len(rows) - 1),
                Phat_max=P[i], amp_at_max=rows[i]["amp"],
                Phat_max_amp_le_0p01=(max(r["Phat"] for r in small) if small else None))


def E319c(T=2000.0, n=2.7e25, rho=1800.0, S=1e9, Sig_floor=1.6e-3, R0=1.0):
    """Equal T, equal shell model and drive; each shell at the minimum Σ allowed by strength (hoop) and the floor."""
    out = {}
    for name, gamma, p in (("photon", 4 / 3, A_RAD * T ** 4 / 3), ("gas", 5 / 3, n * KB * T)):
        Sig = max(Sig_floor, rho * p * R0 / (2 * S))
        r = run(p, Sig, R0, gamma=gamma)
        out[name] = dict(r, Sigma_strength_limited=rho * p * R0 / (2 * S))
    ratio = out["gas"]["P_per_m"] / out["photon"]["P_per_m"]
    return dict(T=T, n=n, rho_recalled=rho, strength_recalled_Pa=S, fluids=out, p_ratio=out["gas"]["p0"] / out["photon"]["p0"],
                P_per_m_ratio=ratio, E319c=bool(ratio >= 1e6))


def E319d(eta, q_max=1e7, Sig=1.6e-3, strain=0.01, E_mod=1e12, rho_m=2200.0, nu=0.17, s_in=1e3, s_rad=100.0):
    """Upper bound P/m ≤ ½ δp (δR/R) ωR/Σ with δp = p, ωR = c_s (elastic, graphene-class: recalled upper bound).
    System: heater/power chain at s_in W/kg and radiator at s_rad W/kg (10 kg/kW, recalled) handling Q = P/η."""
    cs = math.sqrt(2 * E_mod / (rho_m * (1 - nu)))
    rows = []
    for Rw in (0.999, 0.9999):
        T = ((q_max / (1 - Rw)) / SB) ** 0.25
        p = A_RAD * T ** 4 / 3
        shell = 0.5 * p * strain * cs / Sig
        sysm = {}
        for lab, e in (("eta_sim", eta), ("eta_1", 1.0)):
            inv = 1 / shell + 1 / (e * s_in) + (1 - e) / (e * s_rad)
            sysm[lab] = 1 / inv
        rows.append(dict(R_w=Rw, T_wall_K=T, p_Pa=p, c_s=cs, P_per_m_shell=shell, P_per_m_system=sysm))
    return dict(rows=rows, eta_sim=eta, s_in_recalled=s_in, s_rad_recalled=s_rad,
                E319d=bool(max(r["P_per_m_system"]["eta_sim"] for r in rows) < 10))


def main():
    a = E319a()
    print("E319a", json.dumps(a["exponents"]), a["E319a"], flush=True)
    b = E319b()
    print("E319b", b["argmax_bhat"], b["Phat_max"], b["amp_at_max"], b["E319b"], flush=True)
    cc = E319c()
    print("E319c", cc["P_per_m_ratio"], cc["E319c"], flush=True)
    eta = max(r["eta"] for r in b["rows"])          # most favourable simulated efficiency
    d = E319d(eta)
    print("E319d", json.dumps(d["rows"]), d["E319d"], flush=True)
    out = dict(experiment="E319", E319a=a, E319b=b, E319c=cc, E319d=d, H42_6=bool(cc["E319c"] and d["E319d"]))
    json.dump(out, open("../../DATA/E319_shell_scaling.json", "w"), indent=1, default=float)
    print("H42_6", out["H42_6"])


if __name__ == "__main__":
    main()
