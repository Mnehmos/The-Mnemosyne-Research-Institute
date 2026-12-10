"""
CLAUDE-DNUM E199 POST HOC (labelled; written after the registered E199 run, whose failures are kept):
 P1 (E199e): the registered comparison put COMOVING kink counts against Minkowski counts. At the transition the box has
     already expanded by a_c = e^{4/3} (n falls from e^4 n_t to n_t, n ∝ a^-3), so the physical kink density at freeze-out is
     kinks/(a_c L). Compare kinks/a_c with the prescribed-density mean at tau_eff (factor-2 criterion, as registered).
 P2 (E199d): the registered run sampled the vacuum fractions at t_c,max + 4 tau_Q (+0, +400) instead of the registered
     t_settle = 60 offsets (code did not match the registration). Rerun the eps = 2e-3 bias case with fractions at
     (+60, +460); prediction unchanged: the fraction in the higher-energy vacuum (s > 0) decreases in every seed.
 P3 (E199d, eta): the tanh asymmetry adds a hilltop slope V'(0) = lam v^3 eta/4 (= 0.34 here), which deterministically
     selects one vacuum (observed: 0 kinks, all s < 0). Replace by (1 + eta tanh^3(s/v)) (V'(0) = 0, degenerate minima, masses
     m_±^2 = 2 lam v^2 (1 ± eta tanh^3 1)); report fractions (no prediction).
"""
import json, os, math, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import E199_gravitating_vacuum_transitions as E
from E188_vacuum_transitions import lap, count_kinks, LAM, NT, VEV, MC2

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E199_gravitating_vacuum_transitions.json")
d = json.load(open(P))

# P1
ac = math.exp(4 / 3)
lt = np.log([r["tau_Q"] for r in d["A"]]); lm = np.log([r["mean"] for r in d["A"]])
p1 = []
for e in d["E_frw"]:
    pm = float(np.exp(np.interp(math.log(e["tau_eff"]), lt, lm)))
    p1.append(dict(tau_eff=e["tau_eff"], kinks=e["kinks"], kinks_over_ac=e["kinks"] / ac, prescribed=pm, ratio=e["kinks"] / ac / pm))
print("P1", p1, flush=True)

# P2
p2 = [E.run(8, eps=2e-3, frac_times=(60.0, 460.0), t_extra=460.0) for _ in range(3)]
print("P2", p2, flush=True)


# P3: tanh^3 asymmetry (monkey-patch dV through a local run)
def run_t3(tau_Q=8.0, eta=0.3, Lx=2000.0, dx=0.1, cfl=0.25, t_settle=60.0, cap=4.0, t_extra=400.0):
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    tc = 20.0; tend = tc + 4 * tau_Q + t_settle + t_extra
    nf = lambda t: NT * np.exp(np.clip(-(t - tc) / tau_Q, -30, cap))
    s = 1e-6 * E.rng.normal(size=x.size); v = 1e-6 * E.rng.normal(size=x.size)
    def dV(s):
        th = np.tanh(s / VEV); f = 1 + eta * th**3
        return LAM * s * (s * s - VEV**2) * f + (LAM / 4) * (s * s - VEV**2)**2 * eta * 3 * th**2 * (1 - th * th) / VEV
    acc = lambda s, t: lap(s, dx) - dV(s) - nf(t) * s / MC2
    t = 0.0; a = acc(s, t); fr = []; marks = [t_settle, t_settle + t_extra - 1e-9]
    while t < tend:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        while marks and t >= tc + 4 * tau_Q + marks[0]:
            fr.append(float(np.mean(s > 0))); marks.pop(0)
    return count_kinks(s, dx), fr


p3 = [run_t3() for _ in range(3)]
print("P3", p3, flush=True)
d["posthoc"] = dict(P1_frw_physical=p1, P2_bias=p2, P3_tanh3=p3,
                    m_plus2=2 * LAM * VEV**2 * (1 + 0.3 * math.tanh(1)**3), m_minus2=2 * LAM * VEV**2 * (1 - 0.3 * math.tanh(1)**3),
                    hilltop_slope_tanh=LAM * VEV**3 * 0.3 / 4)
d["verdict"]["E199a_note"] = ("FAILED: fitted exponent on [16,128] = %.3f (outside [0.20, 0.45]); cause not established "
                              "(candidates: zero-temperature seeded spinodal growth rather than thermal KZ; coarsening during the "
                              "fixed settle time)" % d["A_fit_exponent_16_128"])
d["verdict"]["E199d_note"] = "FAILED as run: fraction sampling times did not match the registration (code bug)"
d["verdict"]["E199e_note"] = "FAILED as registered: comoving counts compared with physical Minkowski counts (mis-specified)"
d["verdict"]["posthoc_P1_physical_within_2"] = bool(all(0.5 <= r["ratio"] <= 2 for r in p1))
d["verdict"]["posthoc_P2_bias_decreases"] = bool(all(fr[1] < fr[0] for _, fr in p2))
json.dump(d, open(P, "w"), indent=1, default=float)
print(json.dumps(d["verdict"]))
