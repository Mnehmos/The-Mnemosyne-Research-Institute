"""
CLAUDE-DNUM E293 — is relational-geometry formation under E_loc kinetic or thermodynamic? (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run). Energy and moves: E287 (`E286_287_locality.G`).
 census  E_loc = 0 connected components = square-tiled closed surfaces (χ = n − 2n + n = 0: torus or Klein bottle), i.e. free quotients
         of the Z² grid. Orientable Z²/Λ: all HNF lattices of index n; the square complex is determined by the graph when E_loc = 0
         (every 4-cycle is a face), so graph isomorphisms lift to grid symmetries and quotients are isomorphic iff Λ' = gΛ, g ∈ D4;
         hence Σ_classes 1/|Aut| = N_valid(n)/(8n) (orbit–stabiliser). Klein bottles: axis-aligned glide groups
         ⟨(x,y)→(x,y+c), (x,y)→(x+a, s−y)⟩, s ∈ {0,1}; built explicitly, E_loc checked, |Aut| and isomorphism by exact search.
         Diagonal-glide Klein bottles are not included (registered limitation). P₁(N) = w_N/[x^N]exp(Σ w_n xⁿ).
 pt      parallel tempering, 12 replicas, T geometric [0.1, 3.0], swaps every 50 N proposals, N ∈ {30, 50, 64}, 2 seeds, 1.5e5 proposals/replica.
 anneal  N = 64, 10× the E287b schedule (4000 N per decade, T 2.0 → 0.05), 4 seeds.
 hyst    8×8 torus heated T = 0.25 … 3.0 (12 steps, 20 N proposals per step, 3 seeds), then cooled back on the same schedule.
Output: DATA/E293_formation.json
"""
import json, os, math, sys, time
from collections import deque, defaultdict
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E286_287_locality import G, random_regular, metropolis
from graph_tools_cp39 import torus, comps, e
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TS = [0.25 * (3.0 / 0.25)**(i / 11) for i in range(12)]


# ---------------- census ----------------
def quotient_or(a, b, c):
    n = a * c
    def vid(x, y):
        q = y // c; y -= q * c; x -= q * b; return (x % a) * c + y
    E = set()
    for x in range(a):
        for y in range(c):
            u = vid(x, y); E.add(e(u, vid(x + 1, y))); E.add(e(u, vid(x, y + 1)))
    return n, E


def quotient_klein(a, c, s):
    n = a * c
    def vid(x, y):
        while x >= a: x -= a; y = s - y
        while x < 0: x += a; y = s - y
        return x * c + (y % c)
    E = set()
    for x in range(a):
        for y in range(c):
            u = vid(x, y); E.add(e(u, vid(x + 1, y))); E.add(e(u, vid(x, y + 1)))
    return n, E


def valid(n, E, vertex_transitive):
    if len(E) != 2 * n: return False
    deg = defaultdict(int)
    for p, q in E:
        if p == q: return False
        deg[p] += 1; deg[q] += 1
    if any(deg[v] != 4 for v in range(n)): return False
    g = G(n, E)
    if vertex_transitive: return g.local_E(g.region([0])) == 0     # all local terms identical by vertex-transitivity
    return g.total_E() == 0


def iso_count(adj1, adj2, v0, img, limit=None):
    """number of isomorphisms adj1 → adj2 with v0 ↦ img (BFS-ordered backtracking with degree-of-mapped-neighbour pruning)"""
    n = len(adj1); order = []; par = {}; seen = {v0}; q = deque([v0])
    while q:
        u = q.popleft(); order.append(u)
        for w in adj1[u]:
            if w not in seen: seen.add(w); par[w] = u; q.append(w)
    if len(order) != n: return 0
    f = {v0: img}; used = {img}; cnt = [0]
    def rec(i):
        if limit and cnt[0] >= limit: return
        if i == n: cnt[0] += 1; return
        u = order[i]; p = f[par[u]]; mapped = [x for x in adj1[u] if x in f]
        for cand in adj2[p]:
            if cand in used: continue
            if not all(f[x] in adj2[cand] for x in mapped): continue
            if sum(1 for y in adj2[cand] if y in used) != len(mapped): continue
            f[u] = cand; used.add(cand); rec(i + 1); used.discard(cand); del f[u]
    rec(1); return cnt[0]


def adjl(n, E):
    A = [set() for _ in range(n)]
    for p, q in E: A[p].add(q); A[q].add(p)
    return A


def census(nmax):
    w_or = np.zeros(nmax + 1); w_kl = np.zeros(nmax + 1); nvalid = {}; klein = {}
    for n in range(1, nmax + 1):
        cnt = 0
        for a in range(1, n + 1):
            if n % a: continue
            c = n // a
            for b in range(a):
                if a < 3 and c < 3: continue
                nn, E = quotient_or(a, b, c)
                if valid(nn, E, True): cnt += 1
        nvalid[n] = cnt; w_or[n] = cnt / (8.0 * n)
        reps = []
        for a in range(1, n + 1):
            if n % a: continue
            c = n // a
            for s in (0, 1):
                nn, E = quotient_klein(a, c, s)
                if not valid(nn, E, False): continue
                A = adjl(nn, E); key = tuple(sorted(len(comps(nn, E)) for _ in [0]))
                # dedupe by exact isomorphism against kept representatives
                if any(iso_count(A, R, 0, v, limit=1) for R in reps for v in range(nn)): continue
                reps.append(A)
        for A in reps:
            aut = sum(iso_count(A, A, 0, v) for v in range(n)); w_kl[n] += 1.0 / aut
        klein[n] = len(reps)
    return w_or, w_kl, nvalid, klein


def p_single(w, N):
    # [x^N] exp(Σ w_n x^n) by the recurrence for exponential of a power series: N b_N = Σ_{k=1}^N k w_k b_{N−k}
    b = np.zeros(N + 1); b[0] = 1.0
    for m in range(1, N + 1): b[m] = sum(k * w[k] * b[m - k] for k in range(1, m + 1)) / m
    return float(w[N] / b[N]) if b[N] > 0 else None, float(b[N])


# ---------------- sampling ----------------
def pt_job(args):
    N, seed = args; rng = np.random.default_rng(29300 + 100 * N + seed); R = 12
    Ts = [0.1 * (3.0 / 0.1)**(i / (R - 1)) for i in range(R)]
    gs = [G(N, random_regular(N, 4, rng)) for _ in range(R)]; Es = [g.total_E() for g in gs]
    best = (min(Es), None); sweeps = 150000; swap_every = 50 * N; acc_sw = 0; tried_sw = 0; hist = []
    els = [g.edges() for g in gs]
    for step in range(sweeps):
        for r in range(R):
            g = gs[r]; el = els[r]
            (a, b), (c, d) = el[rng.integers(len(el))], el[rng.integers(len(el))]
            if rng.random() < 0.5: a, b = b, a
            dE = g.try_switch(a, b, c, d)
            if dE is None: continue
            if dE <= 0 or rng.random() < math.exp(-dE / Ts[r]):
                g._apply(a, b, c, d); Es[r] += dE
                i1 = el.index((min(a, b), max(a, b))); el[i1] = (min(a, c), max(a, c)); i2 = el.index((min(c, d), max(c, d))); el[i2] = (min(b, d), max(b, d))
                if Es[r] < best[0]: best = (Es[r], [len(x) for x in comps(N, g.edges())])
        if (step + 1) % swap_every == 0:
            for r in range(R - 1):
                tried_sw += 1; dlt = (1 / Ts[r] - 1 / Ts[r + 1]) * (Es[r] - Es[r + 1])
                if dlt >= 0 or rng.random() < math.exp(dlt):
                    gs[r], gs[r + 1] = gs[r + 1], gs[r]; Es[r], Es[r + 1] = Es[r + 1], Es[r]; els[r], els[r + 1] = els[r + 1], els[r]; acc_sw += 1
            hist.append((step + 1, float(Es[0]), float(min(Es))))
    g0 = gs[0]; Ef = g0.total_E(); cs = comps(N, g0.edges())
    return dict(N=N, seed=seed, E_cold_final=Ef, E_best=float(best[0]), best_components=best[1], cold_components=sorted(len(c) for c in cs),
                reached_zero=bool(best[0] == 0), swap_acc=acc_sw / max(tried_sw, 1), hist=hist[::5])


def anneal_job(seed):
    N = 64; rng = np.random.default_rng(29350 + seed); g = G(N, random_regular(N, 4, rng))
    T0, T1 = 2.0, 0.05; steps = int(4000 * N * math.log10(T0 / T1)); Tf = lambda s: T0 * (T1 / T0)**(s / steps)
    rows, E = metropolis(g, Tf, steps, rng, max(1, steps // 20)); cs = comps(N, g.edges())
    return dict(seed=seed, steps=steps, E_final=g.total_E(), comps=sorted(len(c) for c in cs), formed=bool(g.total_E() == 0 and len(cs) == 1), rows=rows[::2])


def hyst_job(seed):
    rng = np.random.default_rng(29380 + seed); n, E = torus((8, 8)); g = G(n, E); out = []
    for phase, temps in (("heat", TS), ("cool", TS[::-1])):
        for T in temps:
            rows, Ef = metropolis(g, lambda s, T=T: T, 20 * n, rng, 20 * n)
            cs = comps(n, g.edges()); out.append(dict(phase=phase, T=T, E_per_N=g.total_E() / n, comps=len(cs)))
    return dict(seed=seed, rows=out)


if __name__ == "__main__":
    t0 = time.time(); part = sys.argv[1]; path = os.path.join(ROOT, "DATA", "E293_formation.json")
    out = json.load(open(path)) if os.path.exists(path) else dict(experiment="E293")
    if part == "census":
        nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 144
        w_or, w_kl, nvalid, klein = census(nmax); w = w_or + w_kl
        # cross-check of the orbit–stabiliser count on small n: explicit |Aut| of every valid orientable quotient vs N_valid/(8n)
        xc = []
        for n in range(25, 41):
            reps = []; tot = 0.0
            for a in range(1, n + 1):
                if n % a: continue
                c = n // a
                for b in range(a):
                    nn, E = quotient_or(a, b, c)
                    if not valid(nn, E, True): continue
                    A = adjl(nn, E)
                    if any(iso_count(A, R, 0, v, limit=1) for R in reps for v in range(nn)): continue
                    reps.append(A); tot += 1.0 / sum(iso_count(A, A, 0, v) for v in range(nn))
            xc.append(dict(n=n, explicit=tot, formula=w_or[n], classes=len(reps)))
        out["census_crosscheck"] = xc; out["census_crosscheck_maxrel"] = float(max(abs(r["explicit"] - r["formula"]) / max(r["formula"], 1e-300) for r in xc if r["formula"] > 0))
        out["census"] = dict(nmax=nmax, n_valid_orientable={str(k): v for k, v in nvalid.items() if v}, klein_classes={str(k): v for k, v in klein.items() if v},
                             w={str(n): float(w[n]) for n in range(nmax + 1) if w[n] > 0})
        out["P1"] = {}
        for N in (50, 64, 100, 144, 256):
            if N <= nmax: p, bN = p_single(w, N); out["P1"][str(N)] = dict(P1=p, labelled_ground_states_over_N_factorial=bN)
        out["E293a_thermo_disfavoured_64"] = bool(out["P1"]["64"]["P1"] < 0.5)
        print("crosscheck", out["census_crosscheck_maxrel"], "P1", out["P1"], flush=True)
    if part == "pt":
        with Pool(4) as p: res = p.map(pt_job, [(N, s) for N in (30, 50, 64) for s in range(2)], chunksize=1)
        out["pt"] = res
        for r in res: print(r["N"], r["seed"], r["E_best"], r["best_components"], r["reached_zero"], round(r["swap_acc"], 3), flush=True)
    if part == "anneal":
        with Pool(4) as p: res = p.map(anneal_job, range(4))
        out["anneal"] = res
        for r in res: print("anneal", r["seed"], r["E_final"], r["comps"], flush=True)
        with Pool(3) as p: hy = p.map(hyst_job, range(3))
        out["hyst"] = hy
        for h in hy: print("hyst", h["seed"], [(r["phase"], round(r["T"], 2), round(r["E_per_N"], 3)) for r in h["rows"]], flush=True)
    if all(k in out for k in ("pt", "anneal", "hyst", "P1")):
        big = [r for r in out["pt"] if r["N"] in (50, 64)] + [dict(N=64, E_best=r["E_final"], reached_zero=r["E_final"] == 0) for r in out["anneal"]]
        no_zero = not any(r["reached_zero"] for r in big); high = min(r["E_best"] / r["N"] for r in big) > 0.3
        Tc = None; hyst_ok = True
        for h in out["hyst"]:
            heat = [r for r in h["rows"] if r["phase"] == "heat"]; cool = [r for r in h["rows"] if r["phase"] == "cool"]
            melt = [r["T"] for r in heat if r["E_per_N"] >= 0.1]; Tm = min(melt) if melt else None
            low_ok = all(r["E_per_N"] < 0.1 for r in heat if Tm is None or r["T"] < Tm)
            hyst_ok = hyst_ok and low_ok and (Tm is not None) and cool[-1]["E_per_N"] > 0.3
            Tc = Tm if Tc is None else min(Tc, Tm or Tc)
        out["E293_kinetic"] = bool(no_zero and high and hyst_ok); out["E293_melt_T"] = Tc
        out["H40_1"] = bool(out["E293_kinetic"] and out["P1"]["64"]["P1"] >= 0.5)
        print("kinetic", out["E293_kinetic"], "H40_1", out["H40_1"], flush=True)
    out["wall_s_" + part] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1, default=float)
