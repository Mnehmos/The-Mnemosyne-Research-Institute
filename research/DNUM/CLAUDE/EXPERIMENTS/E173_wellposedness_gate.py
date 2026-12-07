"""
CLAUDE-DNUM E173 — smooth inhomogeneous collapse-to-ignition: WELL-POSEDNESS GATE (PRS17 / VO13 §5, NEON CI33–CI37 assumed).

VO13: "If the effective matter model is not hyperbolic or otherwise well posed, stop and document the obstruction."
Specified model (E167 / NEON CI18): dust whose spin–torsion correction is the averaged Weyssenhoff term, tied to the dust
(the spin is carried by the fermions, Popławski-type averaging): one perfect fluid with
     eps(n) = A n - alpha n^2,   p(n) = -alpha n^2,   alpha = B / n0^2   (E167: spin term -B a^-6 = -B (n/n0)^2)
plus the symmetron (canonical, hyperbolic, characteristics = light cones; E172a).
Inhomogeneous (spherical or general) evolution of a barotropic perfect fluid is hyperbolic and causal iff the effective sound
speed c_s^2 = dp/deps = p'(n)/eps'(n) satisfies 0 <= c_s^2 <= 1 (standard; linearised Euler: d_t^2 delta = c_s^2 Lap delta).
RESULT (identity): c_s^2 = -2 alpha n / (A - 2 alpha n):
   n < A/(2 alpha):  c_s^2 < 0   -> elliptic in time: short-wavelength growth rate |c_s| k unbounded (Hadamard ill-posed);
   n > A/(2 alpha):  c_s^2 > 1   -> superluminal characteristics (acausal);
   the bounce (eps = 0, n = A/alpha) lies in the superluminal branch: c_s^2 = 2.
PROPOSITION H (proved here). Let bare matter be barotropic with 0 <= p'(n) <= eps'(n) (stable, causal) and add the tied
correction -alpha n^2 to eps and p. If the effective fluid satisfies 0 <= c_s,eff^2 <= 1 at n, then either eps_eff'(n) >= 0, or
p'(n) = eps'(n) (bare matter exactly stiff at n). Proof: c_s,eff^2 = (p' - 2 alpha n)/(eps' - 2 alpha n). If eps' - 2 alpha n < 0,
c_s,eff^2 >= 0 needs p' - 2 alpha n <= 0 and c_s,eff^2 <= 1 needs p' - 2 alpha n >= eps' - 2 alpha n, i.e. p' >= eps'; with
p' <= eps' this forces p' = eps'.  []
Consequence: a hyperbolic, causal, spin-tied fluid can reach a density-driven bounce (eps_eff decreasing to 3k/a^2) only through a
density interval on which the bare matter is exactly stiff (sound speed c). Dust, radiation or any c_s < 1 matter cannot.
Alternatives NOT covered (documented): spin as an independent fluid/field with its own velocity (a negative-energy stiff
component is hyperbolic by itself, c_s^2 = 1, but carries energy unbounded below — ghost-like); Einstein–Cartan–Dirac spinor
fields (hyperbolic; the -alpha n^2 term is only their average); non-barotropic spin evolution.
PRE-REGISTERED:
 E173a  sympy: c_s^2 = -2 alpha n/(A - 2 alpha n) for the tied model; at n = A/alpha, c_s^2 = 2.
 E173b  along the E167 sustained-expansion trajectory (mu 0.3, lam 0.0045, Mc2 55.56), c_s^2 of the fluid sector is outside
        [0, 1] at EVERY sampled time before the bounce (the matter model is never hyperbolic-and-causal).
 E173c  Hadamard test: linearised 1-D acoustic system with c_s^2 = -0.05 and random initial noise of fixed amplitude 1e-10,
        evolved to t = 2 at N = 64, 128, 256, 512 points on a periodic unit interval: the maximum amplitude grows without
        bound with N (each doubling increases it by > 10x) -> no convergent continuum limit.
 E173d  control: the same scheme with c_s^2 = +0.05 keeps the amplitude below 1e-9 for all N.
 E173e  Proposition H checked on random smooth bare EOS families (500 draws): every point with eps_eff' < 0 and
        0 <= c_s,eff^2 <= 1 has |p' - eps'| < 1e-9 eps'.
Output: DATA/E173_wellposedness_gate.json
"""
import json, os, math, sys
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def symbolic():
    n, A, al = sp.symbols("n A alpha", positive=True)
    eps = A * n - al * n**2; p = -al * n**2
    cs2 = sp.simplify(sp.diff(p, n) / sp.diff(eps, n))
    return str(cs2), bool(sp.simplify(cs2 - (-2 * al * n / (A - 2 * al * n))) == 0), bool(sp.simplify(cs2.subs(n, A / al)) == 2)


def e167_trajectory():
    from E167_phase_transition_engine import model, run
    import E167_phase_transition_engine as E
    mu, lam, Mc2 = 0.3, 0.3**2 / 20, 5.0 / 0.09
    md = model(mu, lam, Mc2)
    # re-integrate to the bounce (same set-up as E167.run) and sample
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    v = md["v"]
    f = lambda a: md["A"](v) * md["n0"] / a**3 - md["B"] / a**6 - 3 / a**2
    ag = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in ag])
    i = next(i for i in range(len(ag) - 1) if fv[i] > 0 >= fv[i + 1]); a0 = brentq(f, ag[i], ag[i + 1], xtol=1e-15)
    up = lambda t, y: y[1]; up.direction = 1; up.terminal = True
    s = solve_ivp(md["rhs"], (0, 400), [math.log(a0), 0, v * (1 - 1e-9), 0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01, events=[up])
    al_, H, sig, sd = s.y
    n = md["n0"] * np.exp(-3 * al_); A = np.array([md["A"](x) for x in sig]); alpha = md["B"] / md["n0"]**2
    cs2 = -2 * alpha * n / (A - 2 * alpha * n)
    return dict(n_samples=len(cs2), frac_negative=float(np.mean(cs2 < 0)), frac_superluminal=float(np.mean(cs2 > 1)),
                frac_ok=float(np.mean((cs2 >= 0) & (cs2 <= 1))), cs2_start=float(cs2[0]), cs2_bounce=float(cs2[-1]),
                n_switch=float(np.mean(A) / (2 * alpha)), ok=bool(np.all((cs2 < 0) | (cs2 > 1))))


def acoustic(cs2, N, T=2.0, amp=1e-10, seed=173):
    """Exact spectral solution of d_t d = -d_x u, d_t u = -cs2 d_x d (u = 0 initially). Returns log10 of the RMS amplitude
    (a lower bound on the max), computed in log space: the registered T = 2 overflows double precision at N = 512 when cs2 < 0
    (growth exponent ~ 720), which is itself the ill-posedness being tested."""
    g = np.random.default_rng(seed)
    dx = 1.0 / N
    d = amp * g.standard_normal(N)
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    D = np.fft.fft(d)
    w2 = cs2 * k * k
    logs = []
    for j in range(N):
        if abs(D[j]) == 0: continue
        if w2[j] < 0:
            gT = math.sqrt(-w2[j]) * T
            lf = gT + math.log1p(math.exp(-2 * gT)) - math.log(2)          # log cosh
        elif w2[j] > 0:
            c = abs(math.cos(math.sqrt(w2[j]) * T)); lf = math.log(c) if c > 0 else -1e300
        else:
            lf = 0.0
        logs.append(2 * (math.log(abs(D[j])) + lf))
    logs = np.array(logs); mx = logs.max()
    log_sum = mx + math.log(np.exp(logs - mx).sum())                       # log sum |out_j|^2
    log_rms = 0.5 * log_sum - math.log(N)                                   # Parseval: rms = sqrt(sum|c|^2)/N
    return float(log_rms / math.log(10))


def prop_H(draws=500, seed=1730):
    g = np.random.default_rng(seed); viol = 0; checked = 0; neg_ok = 0
    n = np.linspace(0.01, 5, 4000)
    for _ in range(draws):
        # bare EOS: p'(n) = c2(n) eps'(n), eps'(n) > 0, c2 in [0, 1] smooth, sometimes touching 1 (stiff) on an interval
        a1, a2, a3 = g.uniform(0.2, 3, 3); alpha = g.uniform(0.05, 1.0)
        epsp = a1 + a2 * n + a3 * n**2
        c2 = np.clip(0.5 + 0.8 * np.sin(g.uniform(0.5, 3) * n + g.uniform(0, 6)), 0, 1)
        pp = c2 * epsp
        ee = epsp - 2 * alpha * n; pe = pp - 2 * alpha * n
        with np.errstate(divide="ignore", invalid="ignore"):
            cs = pe / ee
        sel = (ee < 0) & (cs >= 0) & (cs <= 1)
        checked += int(sel.sum())
        viol += int(np.sum(np.abs(pp[sel] - epsp[sel]) > 1e-9 * epsp[sel]))
    return dict(points_with_decreasing_eps_and_causal=checked, violations=viol, ok=bool(viol == 0))


if __name__ == "__main__":
    out = dict(experiment="E173", status="STOPPED at the well-posedness gate (VO13 §5)")
    cs2, okA1, okA2 = symbolic(); out["cs2"] = cs2
    out["e167_trajectory"] = e167_trajectory(); print(out["e167_trajectory"], flush=True)
    out["hadamard"] = [dict(N=N, log10_rms=acoustic(-0.05, N)) for N in (64, 128, 256, 512)]
    out["control"] = [dict(N=N, log10_rms=acoustic(+0.05, N)) for N in (64, 128, 256, 512)]
    print(out["hadamard"], out["control"], flush=True)
    out["prop_H"] = prop_H(); print(out["prop_H"])
    h = [x["log10_rms"] for x in out["hadamard"]]
    out["verdict"] = dict(E173a=bool(okA1 and okA2), E173b=out["e167_trajectory"]["ok"],
                          E173c=bool(all(h[i + 1] > h[i] + 1 for i in range(3))),
                          E173d=bool(all(x["log10_rms"] < -9 for x in out["control"])), E173e=out["prop_H"]["ok"])
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E173_wellposedness_gate.json"), "w"), indent=1, default=float)
