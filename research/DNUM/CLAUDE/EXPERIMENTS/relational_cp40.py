"""
CLAUDE-DNUM CP40 shared relational-geometry machinery (E293, E294, E301). Energy and moves are E287's (`E286_287_locality.G`).
Intrinsic, reversible distance kernel for a 2-switch G → G' (removes ab, cd; adds ac, bd):
    ℓ_f = d_G(a,c) + d_G(b,d) − 2,   ℓ_r = d_{G'}(a,b) + d_{G'}(c,d) − 2,   k_s = exp(−(ℓ_f + ℓ_r)/(2ξ)) = k_s(G' → G).
Graph distances only (no coordinates), BFS capped at DCAP (unreachable or beyond cap counts as DCAP).
Geometry metrics kept separate: connectivity, metric preservation (⟨d⟩ ratio, Spearman ρ vs initial distances), spectral dimension,
information transport (Laplacian λ₂ ratio), structural development (E_loc/N, square order).
"""
import math, os, sys
from collections import deque
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from E286_287_locality import G, random_regular, mean_dist, spectral_dim
from graph_tools_cp39 import torus, comps, e


def bdist(adj, s, t, cap):
    """bounded BFS distance (bidirectional not needed at these sizes); returns cap if > cap or unreachable"""
    if s == t: return 0
    seen = {s}; fr = [s]; d = 0
    while fr and d < cap:
        d += 1; nf = []
        for u in fr:
            for v in adj[u]:
                if v == t: return d
                if v not in seen: seen.add(v); nf.append(v)
        fr = nf
    return cap


def step(g, rng, el_cache, kernel="uniform", xi=1.0, T=None, dcap=16, stats=None):
    """one proposal; returns ΔE (0 if energy off) if accepted else None. kernel ∈ {uniform, sym, naive}; T None ⇒ β = 0."""
    el = el_cache[0]
    (a, b), (c, d) = el[rng.integers(len(el))], el[rng.integers(len(el))]
    if rng.random() < 0.5: a, b = b, a
    A = g.adj
    if len({a, b, c, d}) < 4 or c in A[a] or d in A[b]: return None
    dE = 0.0
    if T is not None:
        dE = g.try_switch(a, b, c, d)
        if dE is None: return None
    pacc = 1.0 if (T is None or dE <= 0) else math.exp(-dE / T)
    if kernel == "uniform":
        if rng.random() >= pacc: return None
        g._apply(a, b, c, d)
    else:
        lf = bdist(A, a, c, dcap) + bdist(A, b, d, dcap) - 2
        if kernel == "naive":
            if rng.random() >= pacc * math.exp(-lf / xi): return None
            g._apply(a, b, c, d)
        else:
            if rng.random() >= pacc * math.exp(-lf / (2 * xi)): return None     # early reject: k_s ≤ e^{−ℓ_f/2ξ}
            g._apply(a, b, c, d)
            lr = bdist(A, a, b, dcap) + bdist(A, c, d, dcap) - 2
            if rng.random() >= math.exp(-lr / (2 * xi)):                       # conditional factor; product = pacc·k_s exactly
                g._apply(a, c, b, d); return None
    # refresh edge list lazily: replace the two edges in place
    i1 = el.index((min(a, b), max(a, b))); el[i1] = (min(a, c), max(a, c))
    i2 = el.index((min(c, d), max(c, d))); el[i2] = (min(b, d), max(b, d))
    if stats is not None: stats["acc"] = stats.get("acc", 0) + 1
    return dE


def all_dist_from(adj, s, n):
    d = [-1] * n; d[s] = 0; q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if d[v] < 0: d[v] = d[u] + 1; q.append(v)
    return d


class Probe:
    """fixed sources/targets for metric preservation"""
    def __init__(self, g, rng, ns=20, nt=20):
        self.src = [int(x) for x in rng.choice(g.n, ns, replace=False)]
        self.tgt = [[int(x) for x in rng.choice(g.n, nt, replace=False)] for _ in self.src]
        self.d0 = self.dists(g); self.md0 = mean_dist(g, np.random.default_rng(1), ns=min(g.n, 32))[0]
        self.lam0 = lam2(g)

    def dists(self, g):
        out = []
        for s, ts in zip(self.src, self.tgt):
            d = all_dist_from(g.adj, s, g.n); out += [d[t] if d[t] >= 0 else g.n for t in ts]
        return np.array(out, float)


def spearman(x, y):
    from scipy.stats import rankdata
    rx, ry = rankdata(x), rankdata(y); rx -= rx.mean(); ry -= ry.mean()
    den = math.sqrt((rx * rx).sum() * (ry * ry).sum()); return float((rx * ry).sum() / den) if den > 0 else 0.0


def lam2(g):
    n = g.n; L = np.zeros((n, n))
    for a in range(n):
        for b in g.adj[a]: L[a, b] = -1
        L[a, a] = len(g.adj[a])
    w = np.linalg.eigvalsh(L); return float(w[1])


def square_order(g):
    tot = 0; good = 0
    for a, b in g.edges():
        tot += 1; good += (g.s_e(a, b) == 2 and g.t_e(a, b) == 0)
    return good / max(tot, 1)


def metrics(g, probe, rng, full=True):
    cs = comps(g.n, g.edges()); largest = max(len(c) for c in cs) / g.n
    out = dict(components=len(cs), largest=largest)
    if probe is not None:
        md, diam = mean_dist(g, rng, ns=min(g.n, 32)); out["mean_d_ratio"] = md / probe.md0; out["diam"] = diam
        out["spearman"] = spearman(probe.d0, probe.dists(g))
        if full: out["lam2_ratio"] = lam2(g) / probe.lam0
    if full:
        out["d_s"] = spectral_dim(g, rng); out["E_per_N"] = g.total_E() / g.n; out["square_order"] = square_order(g)
    return out
