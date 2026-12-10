"""
CLAUDE-DNUM E303 — accepted-move-matched geometric protection (natural track, VO23 §6).
Registered in CLAUDE/VALIDATION/CP41_preregistration.md (commit 7612cb2) before this run.
Question: does the reversible distance kernel k_s (E294) preserve metric structure *per accepted move* (structural selection), or only by
slowing (fewer accepted moves per proposal)? Torus L = 16 (N = 256), β = 0 (no energy). Kernels uniform, k_s ξ ∈ {0.5, 1, 2}; 3 seeds.
Each run continues until A ∈ {N, 2N, 5N, 10N} accepted moves (proposal cap 4e7); metrics recorded at each A.
E303a: at A = 5N, k_s ξ = 1 keeps ⟨d⟩/⟨d⟩₀ above the uniform value (same seed) by > 0.1 in 3/3 seeds; E303b: same at 10N. H41-10 = a ∧ b.
Output: DATA/E303_accepted_matched.json
"""
import json, os, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from relational_cp40 import step, metrics, Probe, G, torus
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
L = 16; N = L * L; CHECK = [N, 2 * N, 5 * N, 10 * N]; CAP = 40_000_000


def job(args):
    kern, xi, seed = args; t0 = time.time()
    rng = np.random.default_rng(30300 + 31 * seed + int(10 * xi)); n, E = torus((L, L)); g = G(n, E)
    probe = Probe(g, np.random.default_rng(30350 + seed)); el = [g.edges()]; stats = {"acc": 0}; rows = []; props = 0; ci = 0
    while ci < len(CHECK) and props < CAP:
        step(g, rng, el, kernel="sym" if kern == "sym" else "uniform", xi=xi, T=None, stats=stats); props += 1
        if stats["acc"] >= CHECK[ci]:
            m = metrics(g, probe, np.random.default_rng(30399 + seed + ci)); m.update(A=CHECK[ci], proposals=props, acc_rate=stats["acc"] / props)
            rows.append(m); ci += 1
    return dict(kernel=kern, xi=xi, seed=seed, rows=rows, capped=ci < len(CHECK), proposals=props, wall_s=time.time() - t0)


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(k, x, s) for (k, x) in (("sym", 0.5), ("sym", 1.0), ("sym", 2.0), ("uniform", 0.0)) for s in range(3)]
    with Pool(4) as p: res = p.map(job, jobs, chunksize=1)
    for r in res: print(r["kernel"], r["xi"], r["seed"], "capped" if r["capped"] else "", [(m["A"], round(m["mean_d_ratio"], 3), round(m["spearman"], 3)) for m in r["rows"]], flush=True)
    get = lambda k, x, s: next(r for r in res if r["kernel"] == k and r["xi"] == x and r["seed"] == s)
    def better(A):
        out = []
        for s in range(3):
            u = get("uniform", 0.0, s); k1 = get("sym", 1.0, s)
            mu = next((m["mean_d_ratio"] for m in u["rows"] if m["A"] == A), None); mk = next((m["mean_d_ratio"] for m in k1["rows"] if m["A"] == A), None)
            out.append(None if (mu is None or mk is None or k1["capped"] and mk is None) else bool(mk - mu > 0.1))
        return out
    a, b = better(5 * N), better(10 * N)
    V = dict(E303a_seeds=a, E303b_seeds=b, E303a=bool(all(x is True for x in a)), E303b=bool(all(x is True for x in b)))
    V["H41_10"] = bool(V["E303a"] and V["E303b"])
    json.dump(dict(experiment="E303", L=L, N=N, checkpoints=CHECK, cap=CAP, runs=res, verdict=V, wall_s=time.time() - t0),
              open(os.path.join(ROOT, "DATA", "E303_accepted_matched.json"), "w"), indent=1, default=float)
    print(json.dumps(V), flush=True)
