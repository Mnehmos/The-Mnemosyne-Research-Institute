"""
CLAUDE-DNUM E214 — vacuum-domain 'ecology' in the E188/E199 1+1 model (VO16 E214). No gravity (Minkowski, physical =
comoving distances; densities quoted per unit length in units of the vacuum mass 1/mu). Vacuum selection here is NOT the
emergence of distinct cosmological geometries (no metric is evolved): domains are regions of different field vacuum.

Model (E188): s_tt = s_xx - dV/ds - (n(t)/MC2) s, V = (lam/4)(s^2 - v^2)^2, n = NT exp(-(t - t_c)/tau_Q) (cap 4 before t_c),
so m_eff^2 = mu^2 (e^{-(t - t_c)/tau_Q} - 1): a quench that is linear near t_c with slope 1/tau_Q and saturates at -mu^2 after
~tau_Q. Seeds 1e-6 (zero-temperature, seeded spinodal growth).
ANALYSIS OF THE E199a ANOMALY (written before running). E199 counted kinks at t_c + 4 tau_Q + 60, i.e. after a coarsening
interval that itself grows ∝ tau_Q; and the spinodal growth time t_* ≈ (1.5 ln(v/1e-6))^{2/3} tau_Q^{1/3} ≈ 8.1 tau_Q^{1/3}
exceeds tau_Q (quench saturated, effectively sudden) for tau_Q <~ 23. Competing hypotheses:
 H1 (sampling/coarsening, = H32-4): counted at a FIXED delay after formation, the exponent is the linear-quench value 1/3.
 H2 (intrinsic): the exponent stays > 0.5 regardless of sampling time.
PRE-REGISTERED:
 E214a  with t_form defined per run as the first time <s^2> >= v^2/2, kinks counted at t_form + 30 give a fitted exponent on
        tau_Q ∈ [64, 512] within [0.20, 0.45] (8 seeds per tau_Q; L = 2000, dx = 0.1). H1 accepted / H2 rejected if so.
 E214b  the E199 sampling (t_c + 4 tau_Q + 60) on the same runs gives an exponent > 0.5 on [16, 128] (reproduces E199a).
 E214c  kink number decreases monotonically in time after t_form + 30 (coarsening) in the seed-averaged record for every tau_Q.
 E214d  inequivalent vacua (tanh^3 asymmetry eta = 0.3: degenerate minima, unequal masses, no hilltop slope; E199 P3) at
        tau_Q = 32, 8 seeds, fractions sampled at t_form + 30 and t_form + 400 (registered times): REPORTED, plus a one-sided
        test: the mean fraction in the HEAVIER-mass vacuum (s > 0) at t_form + 400 is below 0.5 (two-standard-error criterion).
 E214e  REPORTED: kink density in units of mu (kinks/L) and mean domain size at t_form + 30 vs tau_Q.
Output: DATA/E214_vacuum_ecology.json
"""
import json, os, math, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, NT, VEV, MC2, MU

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def run(tau_Q, seed, eta=0.0, Lx=2000.0, dx=0.1, cfl=0.25, cap=4.0, t_after=420.0, every=5.0):
    rng = np.random.default_rng(seed)
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    tc = 20.0
    nf = lambda t: NT * math.exp(min(max(-(t - tc) / tau_Q, -30.0), cap))
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    def dV(s):
        base = LAM * s * (s * s - VEV**2)
        if eta:
            th = np.tanh(s / VEV); f = 1 + eta * th**3
            return base * f + (LAM / 4) * (s * s - VEV**2)**2 * eta * 3 * th**2 * (1 - th * th) / VEV
        return base
    acc = lambda s, t: lap(s, dx) - dV(s) - nf(t) * s / MC2
    t = 0.0; a = acc(s, t); t_form = None; rec = []; nxt = 0.0
    t_e199 = tc + 4 * tau_Q + 60.0; k_e199 = None
    tend = None
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if t_form is None and np.mean(s * s) >= VEV**2 / 2:
            t_form = t; tend = max(t_form + t_after, t_e199 + 1.0); nxt = t_form
        if k_e199 is None and t >= t_e199 and t_form is not None:
            k_e199 = count_kinks(s, dx)
        if t_form is not None and t >= nxt:
            rec.append((t - t_form, count_kinks(s, dx), float(np.mean(s > 0)))); nxt += every
        if tend is not None and t >= tend:
            break
        if t > 1e5:
            break
    return dict(tau_Q=tau_Q, seed=seed, eta=eta, t_form=t_form, t_form_minus_tc=t_form - tc, k_e199=k_e199, rec=rec)


def at(rec, dt):
    r = min(rec, key=lambda z: abs(z[0] - dt)); return r


if __name__ == "__main__":
    out = dict(experiment="E214")
    taus = (16.0, 32.0, 64.0, 128.0, 256.0, 512.0); seeds = range(8)
    runs = []
    for tq in taus:
        for sd in seeds:
            r = run(tq, 1000 + sd); runs.append(r)
            print(tq, sd, round(r["t_form_minus_tc"], 2), at(r["rec"], 30)[1], r["k_e199"], flush=True)
    out["runs"] = runs
    summ = []
    for tq in taus:
        R = [r for r in runs if r["tau_Q"] == tq]
        k30 = np.array([at(r["rec"], 30)[1] for r in R], float); ke = np.array([r["k_e199"] for r in R], float)
        tf = np.array([r["t_form_minus_tc"] for r in R])
        times = sorted(set(round(z[0]) for z in R[0]["rec"]))
        traj = [(tt, float(np.mean([at(r["rec"], tt)[1] for r in R]))) for tt in times if tt >= 30]
        summ.append(dict(tau_Q=tq, k30_mean=float(k30.mean()), k30_sem=float(k30.std(ddof=1) / math.sqrt(len(k30))),
                         kE199_mean=float(ke.mean()), kE199_sem=float(ke.std(ddof=1) / math.sqrt(len(ke))),
                         t_form_minus_tc=float(tf.mean()), density_per_mu=float(k30.mean() / 2000.0 / MU),
                         mean_domain_size_over_mu_inv=float(2000.0 * MU / max(k30.mean(), 1)), traj=traj,
                         monotone_after_30=bool(all(b[1] <= a_[1] + 1e-9 for a_, b in zip(traj, traj[1:])))))
        print(summ[-1]["tau_Q"], summ[-1]["k30_mean"], summ[-1]["kE199_mean"], summ[-1]["t_form_minus_tc"], summ[-1]["monotone_after_30"], flush=True)
    out["summary"] = summ
    sel = lambda lo, hi, key: [s_ for s_ in summ if lo <= s_["tau_Q"] <= hi]
    fit = lambda S, key: float(-np.polyfit(np.log([s_["tau_Q"] for s_ in S]), np.log([s_[key] for s_ in S]), 1)[0])
    out["exponent_k30_64_512"] = fit(sel(64, 512, "k30_mean"), "k30_mean")
    out["exponent_kE199_16_128"] = fit(sel(16, 128, "kE199_mean"), "kE199_mean")
    out["exponent_k30_16_128"] = fit(sel(16, 128, "k30_mean"), "k30_mean")
    print("exponents", out["exponent_k30_64_512"], out["exponent_kE199_16_128"], out["exponent_k30_16_128"], flush=True)
    # E214d inequivalent vacua
    asym = [run(32.0, 2000 + sd, eta=0.3) for sd in seeds]
    sym = [run(32.0, 3000 + sd, eta=0.0) for sd in seeds]
    def fr(R, dtt):
        f = np.array([at(r["rec"], dtt)[2] for r in R]); return float(f.mean()), float(f.std(ddof=1) / math.sqrt(len(f)))
    out["E214d"] = dict(eta=0.3, asym_frac_30=fr(asym, 30), asym_frac_400=fr(asym, 400), sym_frac_30=fr(sym, 30), sym_frac_400=fr(sym, 400),
                        asym_kinks_30=float(np.mean([at(r["rec"], 30)[1] for r in asym])), asym_kinks_400=float(np.mean([at(r["rec"], 400)[1] for r in asym])),
                        sym_kinks_30=float(np.mean([at(r["rec"], 30)[1] for r in sym])), sym_kinks_400=float(np.mean([at(r["rec"], 400)[1] for r in sym])),
                        m2_plus=2 * LAM * VEV**2 * (1 + 0.3 * math.tanh(1)**3), m2_minus=2 * LAM * VEV**2 * (1 - 0.3 * math.tanh(1)**3))
    print(out["E214d"], flush=True)
    f400, se400 = out["E214d"]["asym_frac_400"]
    v = dict(E214a=bool(0.20 <= out["exponent_k30_64_512"] <= 0.45), E214b=bool(out["exponent_kE199_16_128"] > 0.5),
             E214c=bool(all(s_["monotone_after_30"] for s_ in summ)), E214d=bool(f400 + 2 * se400 < 0.5), E214e_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E214_vacuum_ecology.json"), "w"), indent=1, default=float)
