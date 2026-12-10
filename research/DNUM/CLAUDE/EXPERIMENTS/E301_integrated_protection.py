"""
CLAUDE-DNUM E301 — integrated geometric, thermal and temporal protection (CP40; registered in CLAUDE/VALIDATION/CP40_preregistration.md,
commit fc7c8f1, before this run). Random 4-regular start, N = 64, E_loc only (E287 energy; no connectivity, target or global term).
2×2×2 factorial, 6 seeds per cell (paired: seed s gives the same initial graph in every cell), 4.1e5 proposals per run.
  G: uniform kernel | k_s (relational_cp40.step kernel="sym", ξ = 1)
  T: fixed T = 0.3   | cooling T(t) = 2.0·(0.05/2.0)^(t/B)
  C: no cycling      | T(t)·(1 + 0.5 sin(2πt/τ_c)), τ_c = B/8
Registered: integration T iff G+T+C mean final E_loc/N is lower than each single-factor cell (G-only, T-only, C-only) by > 2 SE of the
paired difference, AND its mean largest-component fraction ≥ 0.99. H40-9 T iff integration T AND ≥ 1 G+T+C run forms (E_loc = 0, one component).
Output: DATA/E301_integrated.json
"""
import json, os, sys, math, time, itertools
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from relational_cp40 import step, Probe, metrics, G, random_regular
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
N = 64; B = 410000; SEEDS = range(6)


def Tof(t, cool, cyc):
    T = 2.0 * (0.05 / 2.0)**(t / B) if cool else 0.3
    if cyc: T *= 1 + 0.5 * math.sin(2 * math.pi * t / (B / 8))
    return T


def run(args):
    geo, cool, cyc, seed = args
    rng0 = np.random.default_rng(30100 + seed); g = G(N, random_regular(N, 4, rng0)); probe = Probe(g, np.random.default_rng(30150 + seed))
    rng = np.random.default_rng(30200 + seed); el = [g.edges()]; stats = {}; traj = []; t0 = time.time()
    for t in range(B):
        step(g, rng, el, kernel="sym" if geo else "uniform", xi=1.0, T=Tof(t, cool, cyc), stats=stats)
        if (t + 1) % (B // 20) == 0: traj.append((t + 1, g.total_E() / N))
    m = metrics(g, probe, np.random.default_rng(30250 + seed))
    m.update(geo=geo, cool=cool, cyc=cyc, seed=seed, acc=stats.get("acc", 0) / B, formed=bool(m["E_per_N"] == 0 and m["components"] == 1),
             traj=traj, wall_s=time.time() - t0)
    return m


if __name__ == "__main__":
    t0 = time.time(); jobs = [(g_, c_, y_, s) for g_, c_, y_ in itertools.product((0, 1), (0, 1), (0, 1)) for s in SEEDS]
    with Pool(4) as p: res = p.map(run, jobs, chunksize=1)
    for r in res: print(r["geo"], r["cool"], r["cyc"], r["seed"], round(r["E_per_N"], 4), r["components"], round(r["largest"], 3), round(r["acc"], 4), round(r["wall_s"]), flush=True)
    cell = lambda g_, c_, y_: sorted([r for r in res if (r["geo"], r["cool"], r["cyc"]) == (g_, c_, y_)], key=lambda r: r["seed"])
    summ = {}
    for g_, c_, y_ in itertools.product((0, 1), (0, 1), (0, 1)):
        rs = cell(g_, c_, y_); E = np.array([r["E_per_N"] for r in rs])
        summ[f"G{g_}T{c_}C{y_}"] = dict(mean_E_per_N=float(E.mean()), se=float(E.std(ddof=1) / math.sqrt(len(E))), formed=sum(r["formed"] for r in rs),
                                       largest=float(np.mean([r["largest"] for r in rs])), square_order=float(np.mean([r["square_order"] for r in rs])),
                                       d_s=float(np.mean([r["d_s"] for r in rs])), spearman=float(np.mean([r["spearman"] for r in rs])))
    full = np.array([r["E_per_N"] for r in cell(1, 1, 1)]); comps_ = {}
    for name, key in (("G_only", (1, 0, 0)), ("T_only", (0, 1, 0)), ("C_only", (0, 0, 1))):
        d = np.array([r["E_per_N"] for r in cell(*key)]) - full; se = d.std(ddof=1) / math.sqrt(len(d))
        comps_[name] = dict(mean_diff=float(d.mean()), se=float(se), better_by_2se=bool(d.mean() > 2 * se and d.mean() > 0))
    integ = all(v["better_by_2se"] for v in comps_.values()) and summ["G1T1C1"]["largest"] >= 0.99
    out = dict(experiment="E301", N=N, budget=B, runs=res, cells=summ, paired_vs_full=comps_, integration=bool(integ),
               H40_9=bool(integ and summ["G1T1C1"]["formed"] >= 1), wall_s=time.time() - t0)
    print(json.dumps(dict(cells=summ, paired=comps_, integration=integ, H40_9=out["H40_9"]), indent=1), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E301_integrated.json"), "w"), indent=1, default=float)
