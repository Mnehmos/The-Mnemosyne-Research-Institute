"""
CLAUDE-DNUM E223 — environmental selection without an energy bias; mechanism isolation (VO17; PRS21 §2, 34-A §1, H33-5).
Model: E188/E214 1+1 field, lam = 0.05, v = mu/sqrt(lam), mu = 1, L = 2000, dx = 0.1, tau_Q = 32, seeds 1e-6, t_c = 20.
Quench profile b(t)^2 = v^2 (1 - e^{-(t - t_c)/tau_Q}) (capped at 1 - e^4 before t_c) — IDENTICAL small-amplitude dynamics to E214
(m_eff^2 = -lam b^2 = mu^2 (e^{-(t-t_c)/tau} - 1)).
Variants (eta = asymmetry of the tanh^3 dressing; s > 0 is the HEAVIER vacuum for eta > 0):
 ORIG  E214 potential  V = (lam/4)(s^2 - v^2)^2 (1 + eta T^3) + n(t) s^2/(2 MC2)   — instantaneous bias toward the lighter vacuum (E219).
 DEG   V = (lam/4)(s^2 - b(t)^2)^2 (1 + eta T^3): minima at ±b(t), V = 0 at both, EXACTLY degenerate at all times (principal 34-A).
 LATE  DEG with eta = 0 until t_f' + 10, then eta = 0.3 (asymmetry introduced after domains formed).
 DAMP  DEG, with damping s_tt += -g s_t, g = 0.5, switched on at t_f' + 30 (removes radiation; H33-5 test).
 SYM   DEG with eta = 0 (control).
Formation t_f' = first t > t_c with <s^2> >= b(t)^2/2 (E214 post-hoc definition). T = tanh(s/v).
Mirroring: each seed is run with +eta and -eta; 'lighter fraction' = fraction in s < 0 for +eta, s > 0 for -eta. 8 seeds x 2.
PRE-REGISTERED (fractions f_L of the LIGHTER vacuum; SE over the 16 mirrored runs):
 E223a  DEG: f_L(t_f' + 400) > 0.5 + 2 SE  (selection persists without any energy bias; principal reports 82.6 %).
 E223b  ORIG: f_L(t_f' + 400) > 0.80        (reproduces E214d 0.874 under the mirrored protocol).
 E223c  LATE: f_L(t_f' + 400) > 0.5 + 2 SE.
 E223d  DAMP (H33-5): |f_L(t_f' + 400) - f_L(t_f' + 30)| < 2 SE + 0.05 — radiation removal freezes the composition. If it FAILS,
        H33-5 (fluctuation/radiation-driven selection) is REJECTED for this model.
 E223e  SYM: |f(s>0) - 0.5| < 2 SE + 0.02 at t_f' + 400.
 E223f  REPORTED: trajectories f_L(t), kink counts, and the DEG–ORIG difference (size of the bias contribution).
Output: DATA/E223_degenerate_selection.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, NT, VEV, MC2, MU
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TAU, TC, ETA0 = 32.0, 20.0, 0.3


def run(args):
    variant, seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    nf = lambda t: NT * math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0))
    state = dict(eta=0.0 if variant in ("SYM", "LATE") else sgn * ETA0, g=0.0)
    def acc(s, t):
        eta = state["eta"]; th = np.tanh(s / VEV)
        if variant == "ORIG":
            base = LAM * s * (s * s - VEV**2); q = (s * s - VEV**2)
            dV = base * (1 + eta * th**3) + (LAM / 4) * q * q * eta * 3 * th**2 * (1 - th * th) / VEV + nf(t) * s / MC2
        else:
            b2 = b2f(t); q = s * s - b2
            dV = LAM * s * q * (1 + eta * th**3) + (LAM / 4) * q * q * eta * 3 * th**2 * (1 - th * th) / VEV
        return lap(s, dx) - dV
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None
    while True:
        g = state["g"]
        v += 0.5 * dt * a; v *= (1 - 0.5 * g * dt); s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a; v *= (1 - 0.5 * g * dt)
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf
        if tf is not None:
            if variant == "LATE" and state["eta"] == 0.0 and t >= tf + 10: state["eta"] = sgn * ETA0
            if variant == "DAMP" and state["g"] == 0.0 and t >= tf + 30: state["g"] = 0.5
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, float(np.mean(s > 0)))); nxt += 10.0
            if t >= tf + 400.5: break
    return dict(variant=variant, seed=seed, sgn=sgn, tf_minus_tc=tf - TC, rec=rec)


def at(rec, dtt):
    return min(rec, key=lambda z: abs(z[0] - dtt))


if __name__ == "__main__":
    jobs = [(vname, 5000 + sd, sg) for vname in ("DEG", "ORIG", "LATE", "DAMP", "SYM") for sd in range(8) for sg in (+1, -1)]
    with Pool(4) as p:
        runs = p.map(run, jobs, chunksize=1)
    out = dict(experiment="E223", tau_Q=TAU, eta=ETA0, runs=runs, summary={})
    for vname in ("DEG", "ORIG", "LATE", "DAMP", "SYM"):
        R = [r for r in runs if r["variant"] == vname]
        def st(k, dtt):
            a = np.array([at(r["rec"], dtt)[k] for r in R], float); return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))
        times = [z[0] for z in R[0]["rec"]]
        out["summary"][vname] = dict(fL30=st(2, 30), fL400=st(2, 400), fplus400=st(3, 400), kinks30=st(1, 30), kinks400=st(1, 400),
                                    traj=[(tt, st(2, tt)[0]) for tt in times])
        print(vname, out["summary"][vname]["fL30"], out["summary"][vname]["fL400"], out["summary"][vname]["kinks400"], flush=True)
    S = out["summary"]
    v = dict(E223a=bool(S["DEG"]["fL400"][0] > 0.5 + 2 * S["DEG"]["fL400"][1]), E223b=bool(S["ORIG"]["fL400"][0] > 0.80),
             E223c=bool(S["LATE"]["fL400"][0] > 0.5 + 2 * S["LATE"]["fL400"][1]),
             E223d=bool(abs(S["DAMP"]["fL400"][0] - S["DAMP"]["fL30"][0]) < 2 * S["DAMP"]["fL400"][1] + 0.05),
             E223e=bool(abs(S["SYM"]["fplus400"][0] - 0.5) < 2 * S["SYM"]["fplus400"][1] + 0.02), E223f_reported=True)
    out["bias_contribution_ORIG_minus_DEG"] = S["ORIG"]["fL400"][0] - S["DEG"]["fL400"][0]
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E223_degenerate_selection.json"), "w"), indent=1)
