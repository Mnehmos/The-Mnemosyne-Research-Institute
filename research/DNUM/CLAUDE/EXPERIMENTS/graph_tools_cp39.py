"""
CLAUDE-DNUM CP39 graph utilities (no external graph library; pip installs unavailable in this environment).
- canon(n, edges): canonical certificate of a simple graph by colour refinement + individualisation (exhaustive over the
  target cell, no automorphism pruning); disconnected graphs are canonicalised component-wise (sorted multiset of component
  certificates), which keeps graphs with many isomorphic components (e.g. 3 K4) cheap.
- automorphism count by the same search (number of leaves attaining the canonical certificate), used only as an independent
  cross-check of orbit sizes |O| = n!/|Aut|.
- d-regular switch moves (degree-preserving 2-switches: remove ab, cd; add ac, bd or ad, bc if simple).
"""
from collections import defaultdict
import itertools


def comps(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    seen = [-1] * n; out = []
    for s in range(n):
        if seen[s] >= 0: continue
        st = [s]; seen[s] = len(out); cur = [s]
        while st:
            u = st.pop()
            for w in adj[u]:
                if seen[w] < 0: seen[w] = len(out); st.append(w); cur.append(w)
        out.append(sorted(cur))
    return out


def _refine(adj, col):
    n = len(adj)
    while True:
        sig = [(col[v], tuple(sorted(col[w] for w in adj[v]))) for v in range(n)]
        keys = sorted(set(sig)); idx = {k: i for i, k in enumerate(keys)}
        new = [idx[s] for s in sig]
        if len(keys) == len(set(col)):
            return new
        col = new


def _search(adj, col, best, stats):
    col = _refine(adj, col)
    n = len(adj)
    cells = defaultdict(list)
    for v, c in enumerate(col): cells[c].append(v)
    if len(cells) == n:
        perm = col                                            # vertex v -> label col[v]
        cert = tuple(sorted(tuple(sorted((perm[v], perm[w]))) for v in range(n) for w in adj[v] if v < w))
        if best[0] is None or cert < best[0]:
            best[0] = cert; stats[0] = 1
        elif cert == best[0]:
            stats[0] += 1
        return
    # target: first (lowest colour) among the smallest non-singleton cells
    tgt = min((len(vs), c) for c, vs in cells.items() if len(vs) > 1)[1]
    for v in cells[tgt]:
        c2 = [2 * x for x in col]; c2[v] = 2 * tgt + 1         # individualise v (new colour just above its cell)
        _search(adj, c2, best, stats)


def canon_connected(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    best = [None]; stats = [0]
    _search(adj, [0] * n, best, stats)
    return (n, best[0]), stats[0]


def canon(n, edges, with_aut=False):
    cs = comps(n, edges)
    parts = []; aut = 1
    for c in cs:
        m = {v: i for i, v in enumerate(c)}
        sub = [(m[a], m[b]) for a, b in edges if a in m and b in m]
        cc, a = canon_connected(len(c), sub); parts.append(cc); aut *= a
    parts.sort()
    if with_aut:
        from math import factorial
        mult = defaultdict(int)
        for p in parts: mult[p] += 1
        for k in mult.values(): aut *= factorial(k)
        return tuple(parts), aut
    return tuple(parts)


def e(a, b):
    return (a, b) if a < b else (b, a)


def switch_children(edges):
    """All distinct labelled graphs reachable by one degree-preserving 2-switch (as frozensets)."""
    E = list(edges); S = set(edges); out = []
    for i in range(len(E)):
        a, b = E[i]
        for j in range(i + 1, len(E)):
            c, d = E[j]
            if len({a, b, c, d}) < 4: continue
            for n1, n2 in ((e(a, c), e(b, d)), (e(a, d), e(b, c))):
                if n1 in S or n2 in S: continue
                out.append(frozenset((S - {E[i], E[j]}) | {n1, n2}))
    return out


def torus(dims):
    """Edges of the periodic hypercubic lattice C_{L1} x ... x C_{Ld} (requires all L >= 3)."""
    import numpy as np
    idx = {}; pts = list(itertools.product(*[range(L) for L in dims]))
    for i, p in enumerate(pts): idx[p] = i
    E = set()
    for p in pts:
        for k, L in enumerate(dims):
            q = list(p); q[k] = (q[k] + 1) % L; E.add(e(idx[p], idx[tuple(q)]))
    return len(pts), E


def prism(m):
    """C_m x K2 (cubic ladder ring), n = 2m."""
    E = set()
    for i in range(m):
        E.add(e(i, (i + 1) % m)); E.add(e(m + i, m + (i + 1) % m)); E.add(e(i, m + i))
    return 2 * m, E
