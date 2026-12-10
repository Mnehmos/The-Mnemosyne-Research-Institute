"""
CLAUDE-DNUM E232 POST HOC (written after E232: SINK still selected the lighter vacuum, 0.471 -> 0.771 with coarsening 67.8 -> 15.9;
E232d F, H35-1 falsified-as-registered; E232e F). Registered verdicts unchanged.
Concern: the w = 6 (+4 taper) sink leaves radiation inside ±10 of every wall and in domains shorter than ~20, so residual
near-wall radiation could still drive selection.
 P1  NARROW sink (w = 3, taper 2, every 0.25; wall core width ~ 2/m ≈ 1.5 retained): if f_L(400) - f_L(30) > 0.10 with coarsening,
     selection without radiation is robust to the sink width (H35-1 rejected more strongly); if |Δ| < 2SE + 0.05, the w=6 result is
     attributed to residual near-wall radiation and H35-1 is restored.
 P2  REPORTED: residual kinetic energy inside the retained zones per wall (radiation left near walls), NARROW vs WIDE.
 P3  Calibration repeated for the narrow sink (u = 0.1 kink, |Δu|/u < 2 %).
Output: merged into DATA/E232_radiation_only_removal.json under "posthoc".
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import E232_radiation_only_removal as E
ROOT = E.ROOT


def runN(args):
    seed, sgn = args
    E.W_IN, E.W_TAP = 3.0, 2.0
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: E.VEV**2 * (1 - math.exp(min(max(-(t - E.TC) / E.TAU, -30.0), 4.0)))
    eta = sgn * E.ETA0
    acc = lambda s, t: E.lap(s, dx) - E.dV_deg(s, b2f(t), eta)
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None; ns = None; removed = 0.0
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if tf is None and t > E.TC and np.mean(s * s) >= b2f(t) / 2: tf = t; nxt = tf
        if tf is not None:
            if t >= tf + 30 and (ns is None or t >= ns):
                s, v, de = E.sink(s, v, math.sqrt(b2f(t)), dx); removed += de; a = acc(s, t); ns = (ns or t) + 0.25
            if t >= nxt:
                chi, _ = E.chi_field(s, dx); nk = E.count_kinks(s, dx)
                resid = float(np.sum(0.5 * v * v * chi) * dx) / max(nk, 1)
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), nk, light, float(np.mean(s > 0)), removed, resid)); nxt += 10.0
            if t >= tf + 400.5: break
    return dict(variant="NARROW", seed=seed, sgn=sgn, rec=rec)


if __name__ == "__main__":
    E.W_IN, E.W_TAP = 3.0, 2.0; cal = E.calibration(); print("cal", cal, flush=True)
    with Pool(4) as p: runs = p.map(runN, [(5000 + sd, sg) for sd in range(8) for sg in (+1, -1)], chunksize=1)
    def st(k, dtt):
        pm = np.array([np.mean([E.at(r["rec"], dtt)[k] for r in runs if r["seed"] == sd]) for sd in range(5000, 5008)])
        return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(len(pm)))
    S = dict(fL30=st(2, 30), fL400=st(2, 400), kinks30=st(1, 30), kinks400=st(1, 400), resid_per_wall_100=st(5, 100), resid_per_wall_400=st(5, 400),
             traj=[(z[0], st(2, z[0])[0], st(1, z[0])[0]) for z in runs[0]["rec"]])
    d = S["fL400"][0] - S["fL30"][0]
    ver = dict(P1_robust_selection_without_radiation=bool(d > 0.10 and S["kinks400"][0] < 0.8 * S["kinks30"][0]),
               P1_restores_H35_1=bool(abs(d) < 2 * S["fL400"][1] + 0.05), P3=bool(cal["rel"] < 0.02))
    fn = os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json"); out = json.load(open(fn))
    out["posthoc"] = dict(calibration_narrow=cal, NARROW=S, runs=runs, verdict=ver)
    out["verdict"].update({"posthoc_" + k: v for k, v in ver.items()})
    json.dump(out, open(fn, "w"), indent=1); print(S["fL30"], S["fL400"], S["kinks30"], S["kinks400"], S["resid_per_wall_400"], json.dumps(ver))
