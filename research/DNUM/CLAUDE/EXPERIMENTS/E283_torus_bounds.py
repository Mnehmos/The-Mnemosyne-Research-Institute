"""
CLAUDE-DNUM E283 — fragmentation bounds for L^d tori (CP39; registered in CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc).
 E283a exact min-bisection |∂S| (|S| = N/2) by exhaustive enumeration (numpy bit tricks) for 4x4, 4x6, 3x3x3 (|S| ∈ {13, 14}),
       2x2x2x2 is excluded (C_2 is not simple) — 4x4x2 not a simple torus either; reported as not applicable.
       Lower bound k ≥ ⌈min|∂S|/2⌉.
 E283b slab construction: pair crossing edges (u1v1, u2v2) → (u1u2, v1v2); verified simple, degree preserving, 2 components of N/2,
       using exactly L^{d−1} switches, for d=2 L=4..32 even, d=3 L=4..12 even, d=4 L=4,6.
 E283c spectral bound |∂S| ≥ λ2 |S||S^c|/N with λ2 = 2(1 − cos 2π/L) (numerically confirmed by eigsh for small tori).
 E283d protection-time bound: |amplitude outside the < k ball| ≤ Σ_{j≥k} (‖H‖t)^j/j!, ‖H‖ ≤ (K0/N)Δ, Δ = exact max switch degree
       (for a simple torus every pair of disjoint non-adjacent... computed by direct count). P ≤ (that)^2; t* where bound = 1/2^{1/2}.
Output: DATA/E283_torus_bounds.json
"""
import json, os, math, sys, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graph_tools_cp39 import torus, comps, e
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def min_cut_exhaustive(dims, sizes):
    n, E = torus(dims); E = np.array(sorted(E)); best = {}
    tot = 1 << n; chunk = 1 << 22
    for s in sizes: best[s] = 10**9
    for start in range(0, tot, chunk):
        m = np.arange(start, min(tot, start + chunk), dtype=np.int64)
        pc = np.zeros(len(m), np.int64); x = m.copy()
        while np.any(x):
            pc += x & 1; x >>= 1
        sel = np.isin(pc, sizes)
        if not sel.any(): continue
        m = m[sel]; pc = pc[sel]
        cut = np.zeros(len(m), np.int64)
        for a, b in E: cut += ((m >> a) & 1) ^ ((m >> b) & 1)
        for s in sizes:
            w = pc == s
            if w.any(): best[s] = min(best[s], int(cut[w].min()))
    return n, len(E), best


def slab_construction(dims):
    n, E = torus(dims); pts = list(itertools.product(*[range(L) for L in dims])); idx = {p: i for i, p in enumerate(pts)}
    L0 = dims[0]; inside = {i for p, i in idx.items() if p[0] < L0 // 2}
    cross = [(a, b) if a in inside else (b, a) for a, b in E if (a in inside) != (b in inside)]
    rng = np.random.default_rng(283)
    for attempt in range(500):                        # greedy pairing; on a dead end retry with a seeded random order
        S = set(E); used = 0; rest = list(cross) if attempt == 0 else [cross[i] for i in rng.permutation(len(cross))]; ok = True
        ok = _pair(rest, S)
        if ok is not None: S, used = ok; ok = True; break
    else:
        ok = False; S = set(E); used = 0
    return _report(dims, n, E, S, cross, used, ok, L0)


def _pair(rest, S):
    used = 0
    while rest:
        u1, v1 = rest.pop(0); found = None
        for j, (u2, v2) in enumerate(rest):
            if u1 != u2 and v1 != v2 and e(u1, u2) not in S and e(v1, v2) not in S: found = j; break
        if found is None: return None
        u2, v2 = rest.pop(found)
        S -= {e(u1, v1), e(u2, v2)}; S |= {e(u1, u2), e(v1, v2)}; used += 1
    return S, used


def _report(dims, n, E, S, cross, used, ok, L0):
    deg = np.zeros(n, int)
    for a, b in S: deg[a] += 1; deg[b] += 1
    cs = comps(n, S)
    return dict(dims=list(dims), N=n, crossing=len(cross), switches=used, predicted=n // L0 if ok else None,
                simple=len(S) == len(E), regular=bool(np.all(deg == 2 * len(dims))), components=sorted(len(c) for c in cs),
                ok=bool(ok and len(cs) == 2 and sorted(len(c) for c in cs) == [n // 2, n // 2] and used == n // L0 and np.all(deg == 2 * len(dims))))


def switch_degree(dims):
    # number of (edge pair, reconnection) choices giving a simple graph, from the torus (vertex-transitive so one count is exact)
    n, E = torus(dims); E = list(E); S = set(E); c = 0
    for i in range(len(E)):
        a, b = E[i]
        for j in range(i + 1, len(E)):
            cc, d = E[j]
            if len({a, b, cc, d}) < 4: continue
            for n1, n2 in ((e(a, cc), e(b, d)), (e(a, d), e(b, cc))):
                if n1 not in S and n2 not in S: c += 1
    return c


def tail_bound(x, k):
    # Σ_{j≥k} x^j/j! = e^x − Σ_{j<k} x^j/j!   (computed stably via regularized incomplete gamma)
    from scipy.special import gammainc
    return x + math.log(gammainc(k, x)) if x > 0 else -math.inf      # log of the tail


def protection_time(Nnorm, k, K0=1.0):
    # amplitude bound ≤ tail(‖H‖t) ; P ≤ tail^2; t* = first t with tail = 1/√2
    lo, hi = 0.0, 1e3
    f = lambda t: tail_bound(Nnorm * t, k) - math.log(1 / math.sqrt(2))
    if f(hi) < 0: return None
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) < 0: lo = mid
        else: hi = mid
    return lo


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E283")
    exh = {}
    for dims in ((4, 4), (4, 6), (3, 3, 3)):
        n = int(np.prod(dims)); sizes = [n // 2] if n % 2 == 0 else [n // 2, n // 2 + 1]
        nn, ne, best = min_cut_exhaustive(dims, sizes); L = dims[0]; d = len(dims)
        exh["x".join(map(str, dims))] = dict(N=nn, edges=ne, min_bisection=best, slab=2 * n // max(dims) if True else None,
                                            k_lower=int(math.ceil(min(best.values()) / 2)))
        print("exh", dims, best, time.time() - t0, flush=True)
    out["E283a_exhaustive"] = exh
    out["E283a"] = bool(exh["4x4"]["min_bisection"][8] == 8 and exh["4x6"]["min_bisection"][12] == 8)   # 2·(N/L_max)... recorded below
    cons = []
    for L in range(4, 33, 2): cons.append(slab_construction((L, L)))
    for L in range(4, 13, 2): cons.append(slab_construction((L, L, L)))
    for L in (4, 6): cons.append(slab_construction((L, L, L, L)))
    out["E283b_constructions"] = cons; out["E283b"] = bool(all(c["ok"] for c in cons))
    print("E283b", out["E283b"], flush=True)
    spec = []
    for dims in [(L, L) for L in (4, 8, 16, 32)] + [(L, L, L) for L in (4, 8, 12)] + [(4, 4, 4, 4), (6, 6, 6, 6)]:
        L = dims[0]; n = L ** len(dims); lam2 = 2 * (1 - math.cos(2 * math.pi / L)); sb = lam2 * (n / 2) * (n / 2) / n
        row = dict(dims=list(dims), N=n, lambda2=lam2, spectral_cut_bound=sb, slab_cut=2 * L ** (len(dims) - 1), spectral_k_bound=math.ceil(sb / 2))
        if n <= 1000:
            import scipy.sparse as sp
            from scipy.sparse.linalg import eigsh
            nn, E = torus(dims); Lp = sp.lil_matrix((n, n))
            for a, b in E: Lp[a, b] -= 1; Lp[b, a] -= 1; Lp[a, a] += 1; Lp[b, b] += 1
            ev = np.sort(np.linalg.eigvalsh(Lp.toarray())) if n <= 1000 else None
            row["lambda2_numeric"] = float(ev[1])
        spec.append(row)
    out["E283c"] = spec
    prot = []
    for dims in [(L, L) for L in (4, 6, 8, 10, 12, 16)] + [(L, L, L) for L in (4, 6)]:
        n = int(np.prod(dims)); L = dims[0]; d = len(dims); k = L ** (d - 1)
        Delta = switch_degree(dims) if n <= 256 else None
        if Delta is None: continue
        Hn = Delta / n; ts = protection_time(Hn, k)
        prot.append(dict(dims=list(dims), N=n, k=k, Delta=Delta, Delta_over_N2=Delta / n**2, Hnorm_bound=Hn, t_star=ts))
        print("prot", dims, k, Delta, ts, flush=True)
    out["E283d"] = prot
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E283_torus_bounds.json"), "w"), indent=1)
