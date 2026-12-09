#!/usr/bin/env python3
"""E324 — CP41 audit by independent re-implementation (CP42, VO24 §1; H42-A). Post hoc by construction: no CP41
verdict is changed by anything here (E310a = F and E306b = F stand).

a) E310 resonator, re-implemented, with per-component absolute tolerances (reported, not scored).
b) E306 tolerance sensitivity, rtol 1e-9 vs 1e-11 (with atol 1e-15 vs 1e-17), subset φ0 ∈ {0.1, 0.4}, γ = 0.1,
   seeds 0–3: D and the post-hoc dust difference change by < 1 % of that difference.
c) E311 heat-driven arm integrated directly in SI (T = 2000 K, Σ = 1.6e-3 kg/m², R = 1 m) vs the addendum map
   P/m = P̂ (p/Σ)^{3/2} R^{1/2} with P̂ taken from DATA/E311_controlled_shell.json; 1e-6 relative.
d) E313 Jupiter flyby with Radau vs DOP853: ΔE_probe to 1e-8 relative, closure < 1e-10.
Output DATA/E324_cp41_audit.json
"""
import json, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool

sys.path.insert(0, ".")
G = 6.6743e-11


# ---------------------------------------------------------------- a
def e310(atol_mode, m=1000.0, d=5.0, A=0.1, omega=1.0, Q=100.0, cycles=3000):
    k, b, C = m * omega ** 2, m * omega / Q, G * m * m

    def rhs(t, y):
        x, v, Wa, Wl = y
        xd, vd = A * math.sin(omega * t), A * omega * math.cos(omega * t)
        F, F0 = -C / (d + x - xd) ** 2, -C / (d - xd) ** 2
        return [v, (F - k * x - b * v) / m, -(F - F0) * vd, b * v * v]
    T = cycles * 2 * math.pi / omega
    if atol_mode == "cp41":
        atol = 1e-22
    else:   # per-component: scales from the C4 prediction
        dF = 2 * C * A / d ** 3
        xs = dF / (b * omega)
        Ws = b * (xs * omega) ** 2 * T
        atol = [1e-14 * xs, 1e-14 * xs * omega, 1e-14 * Ws, 1e-14 * Ws]
    s = solve_ivp(rhs, (0, T), [0, 0, 0, 0], method="DOP853", rtol=1e-13, atol=atol)
    x, v, Wa, Wl = s.y[:, -1]
    xd = A * math.sin(omega * T)
    U, U0 = -C / (d + x - xd), -C / d
    El = 0.5 * m * v * v + 0.5 * k * x * x
    W_act = -Wa + (-C) * (1 / (d - xd) - 1 / d)
    resid = W_act - (El + (U - U0) + Wl)
    return dict(atol_mode=atol_mode, W_act=W_act, W_load=Wl, resid=resid,
                resid_rel=abs(resid) / max(abs(W_act), abs(Wl)), nfev=int(s.nfev))


# ---------------------------------------------------------------- b
def e306_job(args):
    kind, phi0, gam, seed, rtol, atol = args
    import E306_backreacting_frw_engine as M
    import E306_posthoc_dust_control as PH
    M.RTOL, M.ATOL = rtol, atol
    if kind == "sc":
        r = M.run_sc(phi0, gam, seed)
        return (kind, phi0, gam, seed, rtol, float(r["D"]))
    D, _ = PH.run_dust(phi0, gam, seed)
    return (kind, phi0, gam, seed, rtol, float(D))


def e306():
    jobs = [(k, p, 0.1, s, rt, at) for k in ("sc", "dust") for p in (0.1, 0.4) for s in range(4)
            for rt, at in ((1e-11, 1e-17), (1e-9, 1e-15))]
    with Pool(2) as pool:
        res = pool.map(e306_job, jobs, chunksize=1)
    stored = json.load(open("../../DATA/E306_backreacting_frw.json"))["runs"]["sc"]
    rows = []
    ok = True
    for p in (0.1, 0.4):
        get = lambda k, rt: np.array([r[5] for r in sorted(res, key=lambda r: r[3]) if r[0] == k and r[1] == p and r[4] == rt])
        dif11 = get("sc", 1e-11).mean() - get("dust", 1e-11).mean()
        dif9 = get("sc", 1e-9).mean() - get("dust", 1e-9).mean()
        st = np.array([r["D"] for r in sorted(stored, key=lambda r: r["seed"]) if r["phi0"] == p and r["gam"] == 0.1])
        ch_D = float(np.max(np.abs(get("sc", 1e-9) - get("sc", 1e-11))))
        ch_dif = abs(dif9 - dif11)
        rows.append(dict(phi0=p, gam=0.1, D_sc_1e11=get("sc", 1e-11).tolist(), D_sc_1e9=get("sc", 1e-9).tolist(),
                         D_stored=st.tolist(), stored_vs_fresh_max=float(np.max(np.abs(st - get("sc", 1e-11)))),
                         dust_minus_osc_1e11=dif11, dust_minus_osc_1e9=dif9, max_change_D=ch_D, change_dif=ch_dif,
                         frac_of_dif=max(ch_D, ch_dif) / abs(dif11)))
        ok = ok and (max(ch_D, ch_dif) / abs(dif11) < 0.01)
    return dict(rows=rows, E324b=bool(ok))


# ---------------------------------------------------------------- c
def e311_si(T=2000.0, Sig=1.6e-3, R0=1.0):
    import E311_controlled_radiation_shell as E
    A = E.make_arm("iii_heat_driven")
    stored = json.load(open("../../DATA/E311_controlled_shell.json"))["arms"]["iii_heat_driven"]
    a_rad = 7.5657e-16
    p = a_rad * T ** 4 / 3
    M = 4 * math.pi * R0 ** 2 * Sig                 # shell mass ↔ m_s = 1
    U0 = 4 * math.pi * R0 ** 3 * p                  # photon gas U = 3pV ↔ U0 = 1
    t0 = R0 * math.sqrt(M / U0)
    s0, b, eps, G0 = A["s0"] * U0 / R0 ** 2, A["b"] * M / t0, A["eps"], E.G0 * U0 * R0
    kap, dl = 0.9, 0.01

    def f(t, y):
        R, V, U, Wl = y
        Q = eps * (1 + kap * math.tanh(-(R / R0 - 1) / dl)) * U0 / t0
        L = eps * (U / U0) / (R / R0) * U0 / t0
        acc = (U / R - 8 * math.pi * s0 * R - G0 / R ** 2 - b * V) / M
        return [V, acc, -(U / R) * V + Q - L, b * V * V]
    ncyc, w0 = A["ncyc"], A["w0"]
    te = np.linspace(0, ncyc * 2 * math.pi / w0, ncyc * 64 + 1)
    atol = [1e-14 * R0, 1e-14 * R0 / t0, 1e-14 * U0, 1e-14 * U0]
    s = solve_ivp(f, (0, te[-1] * t0), [A["R0"] * R0, 0.0, U0, 0.0], method="DOP853", rtol=1e-12, atol=atol, t_eval=te * t0)
    Tc = 2 * math.pi / w0
    i0 = int(np.argmax(te >= (ncyc - 20) * Tc))
    P_si = (s.y[3, -1] - s.y[3, i0]) / ((te[-1] - te[i0]) * t0)
    P_map = stored["P_load_steady"] * (p / Sig) ** 1.5 * math.sqrt(R0)
    amp = 0.5 * (s.y[0, i0:].max() - s.y[0, i0:].min()) / R0
    return dict(T=T, Sigma=Sig, R0=R0, p=p, t0_s=t0, P_per_m_SI=P_si / M, P_per_m_map=P_map,
                rel=abs(P_si / M / P_map - 1), amp_SI=amp, amp_stored=stored["amp_last20_mean"],
                E324c=bool(abs(P_si / M / P_map - 1) < 1e-6),
                audit_note=("CP41 E311e clipped P̂ by (0.01/A)² from A ≈ 0.34; E319 post hoc shows the heat-driven arm has an "
                            "onset threshold (no sustained oscillation at A ≤ 0.01), so the clipped operating point is an "
                            "extrapolation, not a realisable state. CP41 verdict unchanged (conclusion was an upper bound)."))


# ---------------------------------------------------------------- d
def e313():
    import E313_applications as E
    out = {}
    orig = E.solve_ivp
    for meth in ("DOP853", "Radau"):
        E.solve_ivp = (lambda *a, _m=meth, **k: orig(*a, **{**k, "method": _m}))
        t1 = time.time()
        r = E.flyby(0.008)
        out[meth] = dict(dE_probe=float(r["dE_probe"]), closure_rel=float(r["closure_rel"]), rel_dv=float(r["rel_dv"]),
                         wall_s=time.time() - t1)
    E.solve_ivp = orig
    rel = abs(out["Radau"]["dE_probe"] / out["DOP853"]["dE_probe"] - 1)
    return dict(methods=out, rel_dE=rel,
                E324d=bool(rel < 1e-8 and out["Radau"]["closure_rel"] < 1e-10 and out["DOP853"]["closure_rel"] < 1e-10))


def main():
    t0 = time.time()
    a = [e310("cp41"), e310("scaled")]
    print("a", a, flush=True)
    c = e311_si()
    print("c", c, flush=True)
    d = e313()
    print("d", d, flush=True)
    b = e306()
    print("b", json.dumps(b, default=float)[:1500], flush=True)
    out = dict(experiment="E324", label="POST HOC audit (CP41 verdicts unchanged)", E324a=dict(rows=a,
               attainable_1e10=bool(a[1]["resid_rel"] < 1e-10)), E324b=b, E324c=c, E324d=d,
               H42_A=bool(b["E324b"] and c["E324c"] and d["E324d"]), wall_s=time.time() - t0)
    json.dump(out, open("../../DATA/E324_cp41_audit.json", "w"), indent=1, default=float)
    print("H42_A", out["H42_A"])


if __name__ == "__main__":
    main()
