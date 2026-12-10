"""
CLAUDE-DNUM E286–E287 — dynamical suppression of shortcuts and relational locality without embedding (CP39; registered in
CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run).
Intrinsic energy on 4-regular simple graphs (no coordinates):
   E_loc = Σ_e [(s_e − 2)² + t_e] + Σ_{u<w} max(0, c_uw − 2),
   s_e = # 4-cycles through e, t_e = # triangles through e, c_uw = # common neighbours.
 E286a 1D ring N = 2000, p ∈ {0.001, 0.01}, 30 realisations; chord pairs (i,i+r),(i+1,i+1+r) created by one 2-switch of (i,i+1),
       (i+r,i+r+1); span r: uniform / exponential ξ ∈ {5, 20} / power law α ∈ {1.5, 2.5, 3.5}. Registered E273 diagnostic Γ/ω at the
       smallest k. POST HOC (labelled, added before running after noting that the E273 Γ is the second-moment width ‖δH v‖ which
       scales ∝ k for any rewiring): exact spectral function of the k-mode by full diagonalisation; width = half interquartile range
       of the spectral measure; ω = its median − band bottom. Stored separately as E286a_posthoc.
 E286b all 2-switches from the 12x12 torus: ΔE_loc vs span (torus metric of created edges; diagnostic only).
 E287a E_loc = 0 for L x L tori L = 5..12, twisted tori, disjoint unions (additivity ⇒ fragmented zero-energy states).
 E287b anneal from random 4-regular graphs, N ∈ {64, 100, 144}, 6 seeds, T 2.0 → 0.05 geometric, 400 N proposals per decade.
 E287c tori 10x10, 16x16 at T ∈ {0.25, 0.5, 1.0}, 200 N proposals, 4 seeds: persistence and locality.
Output: DATA/E286_287_locality.json
"""
import json, os, math, sys, time
from collections import deque
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graph_tools_cp39 import torus, comps, e
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


class G:
    def __init__(self, n, edges):
        self.n = n; self.adj = [set() for _ in range(n)]
        for a, b in edges: self.adj[a].add(b); self.adj[b].add(a)

    def edges(self):
        return [(a, b) for a in range(self.n) for b in self.adj[a] if a < b]

    def s_e(self, u, v):
        A = self.adj; c = 0
        for x in A[u]:
            if x == v: continue
            for y in A[x]:
                if y != u and y != v and y in A[v]: c += 1
        return c

    def t_e(self, u, v):
        return len(self.adj[u] & self.adj[v])

    def local_E(self, U):
        """energy terms touching vertex set U: edges with both ends in N[U]... we use: all edges with an endpoint in U2, and
        all pairs (u,w) with u in U2, w at distance 2 — U2 = closed 2-neighbourhood is a superset of everything a switch on U changes."""
        A = self.adj; tot = 0.0; seen = set()
        for u in U:
            for w in A[u]:
                k = (u, w) if u < w else (w, u)
                if k in seen: continue
                seen.add(k); tot += (self.s_e(u, w) - 2)**2 + self.t_e(u, w)
        pairs = set()
        for u in U:
            for x in A[u]:
                for w in A[x]:
                    if w != u and w not in A[u]:
                        k = (u, w) if u < w else (w, u)
                        if k in pairs: continue
                        pairs.add(k); c = len(A[u] & A[w]); tot += max(0, c - 2)
        # adjacent pairs also have common neighbours (triangles) — counted by t_e already; c_uw term for adjacent pairs:
        for k in seen:
            u, w = k; c = len(A[u] & A[w]); tot += max(0, c - 2)
        return tot

    def total_E(self):
        return self.local_E(range(self.n))

    def region(self, vs):
        U = set(vs)
        for _ in range(2): U |= {w for u in list(U) for w in self.adj[u]}
        return U

    def try_switch(self, a, b, c, d):
        """replace ab, cd by ac, bd if simple; returns ΔE or None"""
        A = self.adj
        if len({a, b, c, d}) < 4 or c in A[a] or d in A[b] or b not in A[a] or d not in A[c]: return None
        R = self.region((a, b, c, d))
        before = self._E_region(R)
        self._apply(a, b, c, d)
        R2 = R | self.region((a, b, c, d))
        after = self._E_region(R2); self._apply(a, c, b, d)        # undo: ac, bd → ab, cd
        before2 = before if R2 == R else self._E_region(R2)
        return after - before2

    def _E_region(self, R):
        # energy of all terms whose support intersects R; computed as local_E restricted to R (pairs/edges with an endpoint in R)
        return self.local_E(R)

    def _apply(self, a, b, c, d):
        A = self.adj; A[a].discard(b); A[b].discard(a); A[c].discard(d); A[d].discard(c)
        A[a].add(c); A[c].add(a); A[b].add(d); A[d].add(b)


def twisted_torus(L, s):
    n = L * L; E = set()
    for x in range(L):
        for y in range(L):
            i = x * L + y; E.add(e(i, x * L + (y + 1) % L))
            nx = x + 1
            if nx == L: E.add(e(i, 0 * L + (y + s) % L))
            else: E.add(e(i, nx * L + y))
    return n, E


def random_regular(n, d, rng):
    while True:
        stubs = np.repeat(np.arange(n), d); rng.shuffle(stubs); E = set(); ok = True
        for i in range(0, len(stubs), 2):
            a, b = int(stubs[i]), int(stubs[i + 1])
            if a == b or e(a, b) in E: ok = False; break
            E.add(e(a, b))
        if ok: return E


def mean_dist(g, rng, ns=16):
    md = []; diam = 0
    for s in rng.choice(g.n, min(ns, g.n), replace=False):
        d = {int(s): 0}; q = deque([int(s)])
        while q:
            u = q.popleft()
            for v in g.adj[u]:
                if v not in d: d[v] = d[u] + 1; q.append(v)
        md.append(np.mean(list(d.values()))); diam = max(diam, max(d.values()))
    return float(np.mean(md)), int(diam)


def spectral_dim(g, rng, tmax=60, walkers=4000):
    # return probability of lazy random walk, P(t) ~ t^{-ds/2} fitted on t ∈ [8, tmax] (largest component)
    cs = comps(g.n, g.edges()); big = max(cs, key=len); nodes = np.array(sorted(big)); nb = [list(g.adj[u]) for u in range(g.n)]
    start = rng.choice(nodes, walkers); pos = start.copy(); ret = []
    for t in range(1, tmax + 1):
        mv = rng.random(walkers) < 0.5
        for i in np.nonzero(mv)[0]: pos[i] = nb[pos[i]][rng.integers(len(nb[pos[i]]))]
        ret.append(np.mean(pos == start))
    ts = np.arange(1, tmax + 1); m = (ts >= 8) & (np.array(ret) > 0)
    if m.sum() < 3: return None
    return float(-2 * np.polyfit(np.log(ts[m]), np.log(np.array(ret)[m]), 1)[0])


def metropolis(g, T_of_step, steps, rng, record_every, L=None):
    E = g.total_E(); rows = []; el = g.edges()
    for step in range(steps + 1):
        if step % record_every == 0:
            cs = comps(g.n, g.edges()); md, diam = mean_dist(g, rng)
            rows.append(dict(step=step, T=T_of_step(step), E=E, comps=len(cs), largest=max(len(c) for c in cs) / g.n, mean_d=md, diam=diam))
        if step == steps: break
        T = T_of_step(step); el = g.edges()
        (a, b), (c, d) = el[rng.integers(len(el))], el[rng.integers(len(el))]
        if rng.random() < 0.5: a, b = b, a
        dE = g.try_switch(a, b, c, d)
        if dE is None: continue
        if dE <= 0 or rng.random() < math.exp(-dE / T): g._apply(a, b, c, d); E += dE
    return rows, E


def e287b_job(args):
    N, seed = args; rng = np.random.default_rng(2870 + 1000 * N + seed); g = G(N, random_regular(N, 4, rng))
    T0, T1 = 2.0, 0.05; dec = math.log10(T0 / T1); steps = int(400 * N * dec)
    Tf = lambda s: T0 * (T1 / T0)**(s / steps)
    rows, E = metropolis(g, Tf, steps, rng, max(1, steps // 20))
    Eexact = g.total_E(); cs = comps(g.n, g.edges())
    ds = spectral_dim(g, rng)
    return dict(N=N, seed=seed, steps=steps, rows=rows, E_final=Eexact, E_tracked=E, comps=len(cs), sizes=sorted(len(c) for c in cs),
                largest=max(len(c) for c in cs) / N, spectral_dim=ds, formed=bool(Eexact == 0 and len(cs) == 1))


def e287c_job(args):
    L, T, seed = args; rng = np.random.default_rng(28700 + 100 * L + int(100 * T) + seed); n, E = torus((L, L)); g = G(n, E)
    md0, _ = mean_dist(g, rng, ns=n if n <= 256 else 32)
    steps = 200 * n; rows, Ef = metropolis(g, lambda s: T, steps, rng, max(1, steps // 20))
    pos = [(i // L, i % L) for i in range(n)]
    def td(a, b):
        dx = abs(pos[a][0] - pos[b][0]); dy = abs(pos[a][1] - pos[b][1]); return min(dx, L - dx) + min(dy, L - dy)
    sc = float(np.mean([td(a, b) > 1 for a, b in g.edges()])); cs = comps(n, g.edges()); md, diam = mean_dist(g, rng, ns=32)
    return dict(L=L, T=T, seed=seed, rows=rows, E_final=g.total_E(), shortcut_frac=sc, largest=max(len(c) for c in cs) / n,
                mean_d_ratio=md / md0, persist=bool(max(len(c) for c in cs) == n and md / md0 >= 0.8))


def e286a_job(args):
    kind, par, p, rep = args; N = 2000; rng = np.random.default_rng(2860 + rep + int(1000 * p) * 7 + hash((kind, par)) % 1000)
    E = set(e(i, (i + 1) % N) for i in range(N)); ns = int(round(p * N)); done = 0; tries = 0
    while done < ns and tries < 100000:
        tries += 1; i = int(rng.integers(N))
        if kind == "uniform": r = int(rng.integers(2, N - 1))
        elif kind == "exp": r = 2 + int(rng.geometric(1 - math.exp(-1 / par))) - 1
        else: r = int(np.floor(2 * (1 - rng.random())**(-1 / (par - 1))))
        if r < 2 or r > N // 2: continue
        a, b, c, d = i, (i + 1) % N, (i + r) % N, (i + r + 1) % N
        if e(a, b) not in E or e(c, d) not in E or len({a, b, c, d}) < 4: continue
        n1, n2 = e(a, c), e(b, d)
        if n1 in E or n2 in E: continue
        E -= {e(a, b), e(c, d)}; E |= {n1, n2}; done += 1
    A = np.zeros((N, N))
    for a, b in E: A[a, b] = A[b, a] = 1
    H = -A; x = np.arange(N); ks = 2 * np.pi * np.array([1, 2, 4, 8, 16, 32, 64]) / N
    reg = []
    for k in ks:
        v = np.exp(1j * k * x) / math.sqrt(N); Hv = H @ v; m = float(np.real(np.vdot(v, Hv))); var = float(np.real(np.vdot(Hv, Hv)) - m * m)
        reg.append((m + 2.0, math.sqrt(max(var, 0))))
    w, U = np.linalg.eigh(H); ph = []
    for k in ks:
        v = np.exp(1j * k * x) / math.sqrt(N); wt = np.abs(U.T @ v)**2; c = np.cumsum(wt) / wt.sum()
        q1, q2, q3 = (w[np.searchsorted(c, q)] for q in (0.25, 0.5, 0.75)); ph.append((q2 - w[0], (q3 - q1) / 2))
    return dict(kind=kind, par=par, p=p, rep=rep, chords=done, k=ks.tolist(), reg_omega=[r[0] for r in reg], reg_Gamma=[r[1] for r in reg],
                ph_omega=[r[0] for r in ph], ph_Gamma=[r[1] for r in ph])


if __name__ == "__main__":
    from multiprocessing import Pool
    t0 = time.time(); part = sys.argv[1]; path = os.path.join(ROOT, "DATA", "E286_287_locality.json")
    out = json.load(open(path)) if os.path.exists(path) else dict(experiment="E286-E287")
    if part == "static":
        z = []
        for L in range(5, 13):
            n, E = torus((L, L)); z.append(dict(graph=f"torus{L}", E=G(n, E).total_E()))
            for s in (1, 2):
                n, E = twisted_torus(L, s); z.append(dict(graph=f"twisted{L}s{s}", E=G(n, E).total_E()))
        n1, E1 = torus((5, 5)); n2, E2 = torus((6, 6)); EU = set(E1) | {e(a + n1, b + n1) for a, b in E2}
        z.append(dict(graph="torus5+torus6", E=G(n1 + n2, EU).total_E(), components=len(comps(n1 + n2, EU))))
        n, E = torus((4, 4)); z.append(dict(graph="torus4 (control, expected > 0)", E=G(n, E).total_E()))
        out["E287a"] = z; out["E287a_pass"] = bool(all(r["E"] == 0 for r in z if "control" not in r["graph"]))
        print("E287a", out["E287a_pass"], [(r["graph"], r["E"]) for r in z if r["E"] != 0], flush=True)
        # E286b
        L = 12; n, E = torus((L, L)); g = G(n, E); el = g.edges(); pos = [(i // L, i % L) for i in range(n)]
        def td(a, b):
            dx = abs(pos[a][0] - pos[b][0]); dy = abs(pos[a][1] - pos[b][1]); return min(dx, L - dx) + min(dy, L - dy)
        rows = {}; E0 = g.total_E()
        for i in range(len(el)):
            for j in range(i + 1, len(el)):
                a, b = el[i]; c, d = el[j]
                for (p1, p2, p3, p4) in ((a, b, c, d), (b, a, c, d)):
                    dE = g.try_switch(p1, p2, p3, p4)
                    if dE is None: continue
                    span = max(td(p1, p3), td(p2, p4)); rows.setdefault(span, []).append(dE)
        # spot-check incremental ΔE against full recomputation
        rng = np.random.default_rng(2862); chk = 0.0
        for _ in range(40):
            (a, b), (c, d) = el[rng.integers(len(el))], el[rng.integers(len(el))]
            dE = g.try_switch(a, b, c, d)
            if dE is None: continue
            g._apply(a, b, c, d); full = g.total_E() - E0; g._apply(a, c, b, d); chk = max(chk, abs(full - dE))
        out["E286b_incremental_check_maxdev"] = chk
        out["E286b"] = {str(s): dict(n=len(v), min=float(min(v)), mean=float(np.mean(v)), max=float(max(v))) for s, v in sorted(rows.items())}
        far = [v for s, v in rows.items() if s >= 4]; mins = sorted(set(float(min(v)) for v in far)); means = [float(np.mean(v)) for v in far]
        out["E286b_pass"] = bool(len(mins) == 1 and (max(means) - min(means)) < 1e-9)
        out["E286b_min_dE_far"] = mins
        print("E286b", chk, out["E286b_pass"], {s: (v["min"], round(v["mean"], 3)) for s, v in out["E286b"].items()}, flush=True)
    if part == "anneal":
        with Pool(4) as p: res = p.map(e287b_job, [(N, s) for N in (64, 100, 144) for s in range(6)])
        out["E287b"] = res; out["E287b_formed"] = {str(N): sum(r["formed"] for r in res if r["N"] == N) for N in (64, 100, 144)}
        out["E287b_pass"] = bool(all(v >= 1 for v in out["E287b_formed"].values()))
        for r in res: print(r["N"], r["seed"], r["E_final"], r["comps"], r["sizes"][-3:], r["spectral_dim"], flush=True)
        with Pool(4) as p: res = p.map(e287c_job, [(L, T, s) for L in (10, 16) for T in (0.25, 0.5, 1.0) for s in range(4)])
        out["E287c"] = res
        out["E287c_persist"] = {f"{L}|{T}": sum(r["persist"] for r in res if r["L"] == L and r["T"] == T) for L in (10, 16) for T in (0.25, 0.5, 1.0)}
        print("E287c", out["E287c_persist"], flush=True)
    if part == "ring":
        jobs = [(k, par, p, r) for (k, par) in (("uniform", 0), ("exp", 5), ("exp", 20), ("pow", 1.5), ("pow", 2.5), ("pow", 3.5))
                for p in (0.001, 0.01) for r in range(30)]
        with Pool(4) as pl: res = pl.map(e286a_job, jobs)
        summ = {}
        for (k, par) in (("uniform", 0), ("exp", 5), ("exp", 20), ("pow", 1.5), ("pow", 2.5), ("pow", 3.5)):
            for p in (0.001, 0.01):
                rs = [r for r in res if r["kind"] == k and r["par"] == par and r["p"] == p]
                ro = np.mean([r["reg_omega"] for r in rs], 0); rg = np.mean([r["reg_Gamma"] for r in rs], 0)
                po = np.mean([r["ph_omega"] for r in rs], 0); pg = np.mean([r["ph_Gamma"] for r in rs], 0)
                summ[f"{k}|{par}|{p}"] = dict(k=rs[0]["k"], reg_ratio=(rg / np.maximum(ro, 1e-15)).tolist(), ph_ratio=(pg / np.maximum(po, 1e-15)).tolist(),
                                              chords=float(np.mean([r["chords"] for r in rs])))
        out["E286a"] = summ
        out["E286a_uniform_pass"] = bool(all(summ[f"uniform|0|{p}"]["reg_ratio"][0] > 1 for p in (0.001, 0.01)))
        out["E286a_exp_pass"] = bool(all(summ[f"exp|{x}|{p}"]["reg_ratio"][0] < 1 for x in (5, 20) for p in (0.001, 0.01)))
        out["E286a_posthoc_exp_ph_below1"] = bool(all(summ[f"exp|{x}|{p}"]["ph_ratio"][0] < 1 for x in (5, 20) for p in (0.001, 0.01)))
        for k, v in summ.items(): print(k, np.round(v["reg_ratio"], 3).tolist(), np.round(v["ph_ratio"], 3).tolist(), flush=True)
    out["wall_s_" + part] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
