"""
CLAUDE-DNUM E214 POST HOC (labelled). Registered E214 outcomes are preserved in DATA/E214_vacuum_ecology.json.
Diagnosed registration defect: E214a defined formation as <s^2> >= v^2/2 (the FINAL vacuum). Because the effective minimum
grows as v_inst^2 = v^2 (1 - e^{-(t - t_c)/tau_Q}), that criterion is met only near t_c + tau_Q ln 2 (measured t_form - t_c =
38.7 / 98.6 / 194.9 / 385.8 for tau_Q = 64 / 128 / 256 / 512, i.e. ∝ tau_Q), long after the spinodal freeze-out
t_* ∝ tau_Q^{1/3}; so E214a counted after a tau_Q-proportional coarsening interval and did not test H1 cleanly.
Fix (written before running):
 t_f'  = first t > t_c with <s^2> >= v_inst(t)^2 / 2 (formation relative to the instantaneous minimum).
 P1    kinks at t_f' + 30: fitted exponent on tau_Q ∈ [64, 512] within [0.20, 0.45]    (H1 predicts ~1/3 for a linear quench).
 P2    kinks at t_c + 2 (t_f' - t_c) (a KZ-time-proportional delay): exponent on [64, 512] within [0.20, 0.45].
 P3    REPORTED: (t_f' - t_c) vs tau_Q power (expected ~1/3 up to logs).
Same model, L, dx, seeds 1000–1007 as E214; 8 seeds per tau_Q.
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, NT, VEV, MC2, MU
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def run(args):
    tau_Q, seed = args
    Lx, dx, cfl, tc = 2000.0, 0.1, 0.25, 20.0
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    nf = lambda t: NT * math.exp(min(max(-(t - tc) / tau_Q, -30.0), 4.0))
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    acc = lambda s, t: lap(s, dx) - LAM * s * (s * s - VEV**2) - nf(t) * s / MC2
    t = 0.0; a = acc(s, t); tf = None; k1 = k2 = None
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if tf is None and t > tc and np.mean(s * s) >= VEV**2 * (1 - math.exp(-(t - tc) / tau_Q)) / 2:
            tf = t
        if tf is not None:
            if k1 is None and t >= tf + 30: k1 = count_kinks(s, dx)
            if k2 is None and t >= tc + 2 * (tf - tc): k2 = count_kinks(s, dx)
            if k1 is not None and k2 is not None: break
        if t > 1e5: break
    return dict(tau_Q=tau_Q, seed=seed, tf_minus_tc=tf - tc, k_tf30=k1, k_2tf=k2)


if __name__ == "__main__":
    taus = (64.0, 128.0, 256.0, 512.0)
    with Pool(3) as p:
        runs = p.map(run, [(tq, 1000 + sd) for tq in taus for sd in range(8)])
    summ = []
    for tq in taus:
        R = [r for r in runs if r["tau_Q"] == tq]
        g = lambda k: (float(np.mean([r[k] for r in R])), float(np.std([r[k] for r in R], ddof=1) / math.sqrt(len(R))))
        summ.append(dict(tau_Q=tq, k_tf30=g("k_tf30"), k_2tf=g("k_2tf"), tf_minus_tc=g("tf_minus_tc"))); print(summ[-1], flush=True)
    lt = np.log(taus)
    sl = lambda k: float(np.polyfit(lt, np.log([s_[k][0] for s_ in summ]), 1)[0])
    out = dict(experiment="E214_posthoc", runs=runs, summary=summ, exp_P1=-sl("k_tf30"), exp_P2=-sl("k_2tf"), tf_power_P3=sl("tf_minus_tc"))
    out["verdict"] = dict(P1=bool(0.20 <= out["exp_P1"] <= 0.45), P2=bool(0.20 <= out["exp_P2"] <= 0.45), P3_reported=True)
    print(out["exp_P1"], out["exp_P2"], out["tf_power_P3"], out["verdict"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E214_posthoc.json"), "w"), indent=1)
