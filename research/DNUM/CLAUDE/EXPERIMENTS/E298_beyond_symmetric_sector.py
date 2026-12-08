"""
CLAUDE-DNUM E298 — quantum switch dynamics beyond the S_N-symmetric sector (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run).
H = −(K0/N) A_sw, K0 = 1. A labelled start |G0⟩ is Aut(G0)-invariant, so its exact evolution stays in the Aut(G0)-invariant
subspace, spanned by Aut(G0)-orbits o of labelled graphs: ⟨o'|A|o⟩ = n(o→o')√(|o|/|o'|) = √(n(o→o')n(o'→o)).
That subspace contains every S_N irrep with an Aut(G0)-fixed vector; |G0⟩ has weight |Aut(G0)|/N! in the symmetric sector.
Families: rings C_N, N = 8, 9, 10 (2-regular) and the cube Q3 = prism C4×K2 (cubic, N = 8).
 E298a  full labelled evolution (ring 8, cube) = orbit evolution to 1e-10 at 20 times; symmetric initial state in the orbit basis =
        symmetric-sector (E284 method) evolution to 1e-10; detailed balance n|o| to 1e-12.
 E298b  log–log slope of P_disc on t ∈ [1e-3, 1e-2] = 2k within 1 % (k = switch distance to the nearest disconnected graph).
 E298c  diagonal ensemble P̄_disc vs microcanonical (energy window = spread of |G0⟩) and vs symmetric sector; protection iff
        P̄_disc < 0.5 P_mc AND P̄_0 above the 90th percentile of orbit starts.
Output: DATA/E298_beyond_symmetric.json
"""
import json, os, math, sys, time, itertools
from collections import deque, defaultdict
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
sys.path.insert(0, os.path.dirname(__file__))
from graph_tools_cp39 import canon, comps, prism, e
from E284_dynamical_fragmentation import enumerate_classes
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TIMES = np.geomspace(1e-2, 50, 20)


def automorphisms(n, E0):
    """all vertex permutations preserving E0 (backtracking; small graphs)"""
    adj = [set() for _ in range(n)]
    for a, b in E0: adj[a].add(b); adj[b].add(a)
    out = []
    def bt(m, used):
        v = len(m)
        if v == n: out.append(tuple(m)); return
        for w in range(n):
            if w in used or len(adj[w]) != len(adj[v]): continue
            if all(((u in adj[v]) == (m[u] in adj[w])) for u in range(v)):
                m.append(w); used.add(w); bt(m, used); m.pop(); used.discard(w)
    bt([], set()); return out


class Space:
    def __init__(self, n, E0):
        self.n = n; pairs = list(itertools.combinations(range(n), 2)); self.bit = {p: i for i, p in enumerate(pairs)}; self.pairs = pairs
        self.auts = automorphisms(n, E0)
        self.emap = [[self.bit[e(g[a], g[b])] for (a, b) in pairs] for g in self.auts]
        self.m0 = self.mask(E0)

    def mask(self, E): return sum(1 << self.bit[e(a, b)] for a, b in E)

    def edges(self, m):
        out = []; i = 0
        while m:
            if m & 1: out.append(self.pairs[i])
            m >>= 1; i += 1
        return out

    def image(self, m, k):
        em = self.emap[k]; r = 0; i = 0
        while m:
            if m & 1: r |= 1 << em[i]
            m >>= 1; i += 1
        return r

    def rep(self, m):
        best = m; stab = 0
        for k in range(len(self.auts)):
            im = self.image(m, k)
            if im < best: best = im
        for k in range(len(self.auts)):
            if self.image(best, k) == best: stab += 1
        return best, stab

    def children(self, m):
        E = self.edges(m); S = m; out = []
        for i in range(len(E)):
            a, b = E[i]
            for j in range(i + 1, len(E)):
                c, d = E[j]
                if len({a, b, c, d}) < 4: continue
                for n1, n2 in ((e(a, c), e(b, d)), (e(a, d), e(b, c))):
                    b1, b2 = 1 << self.bit[n1], 1 << self.bit[n2]
                    if S & b1 or S & b2: continue
                    out.append((S & ~(1 << self.bit[e(a, b)]) & ~(1 << self.bit[e(c, d)])) | b1 | b2)
        return out


def build_orbit_space(n, E0):
    S = Space(n, E0); r0, st0 = S.rep(S.m0); idx = {r0: 0}; reps = [r0]; stab = [st0]; q = deque([r0]); cnt = []
    while q:
        r = q.popleft(); c = defaultdict(int)
        for ch in S.children(r):
            rc, sc = S.rep(ch)
            if rc not in idx: idx[rc] = len(reps); reps.append(rc); stab.append(sc); q.append(rc); cnt.append(None)
            c[idx[rc]] += 1
        while len(cnt) < len(reps): cnt.append(None)
        cnt[idx[r]] = c
    G = len(S.auts); size = np.array([G // s for s in stab], float)
    rows, cols, vals = [], [], []; db = 0.0
    for i, c in enumerate(cnt):
        for j, k in c.items():
            rows.append(j); cols.append(i); vals.append(k * math.sqrt(size[i] / size[j]))
            kb = cnt[j].get(i, 0); db = max(db, abs(k * size[i] - kb * size[j]))
    A = sp.csr_matrix((vals, (rows, cols)), shape=(len(reps), len(reps)))
    disc = np.array([len(comps(n, S.edges(r))) > 1 for r in reps])
    return S, reps, size, A, disc, db


def taylor_evolve(H, psi0, t, nmax=60):
    out = psi0.astype(complex).copy(); term = psi0.astype(complex).copy()
    for k in range(1, nmax):
        term = (-1j * t / k) * (H @ term); out += term
        if np.max(np.abs(term)) < 1e-18: break
    return out


def family(name, n, E0, full_check):
    t0 = time.time(); S, reps, size, A, disc, db = build_orbit_space(n, E0); M = len(reps); H = (-(1.0 / n) * A).tocsr()
    sym = float(abs(H - H.T).max()) if H.nnz else 0.0
    res = dict(family=name, n=n, aut=len(S.auts), orbits=M, labelled_states=float(size.sum()), detailed_balance_maxdev=db, H_asym=sym,
               weight_in_symmetric_sector=len(S.auts) / math.factorial(n))
    psi0 = np.zeros(M); psi0[0] = 1.0
    # switch distance k to nearest disconnected orbit
    adj = [[] for _ in range(M)]; Ac = A.tocoo()
    for i, j in zip(Ac.row, Ac.col): adj[j].append(i)
    dist = {0: 0}; q = deque([0])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in dist: dist[v] = dist[u] + 1; q.append(v)
    k = min(dist[i] for i in range(M) if disc[i]); res["k_switch"] = k
    # E298b short-time slope
    ts = np.geomspace(1e-3, 1e-2, 8); P = [float(np.sum(np.abs(taylor_evolve(H, psi0, t)[disc])**2)) for t in ts]
    slope = float(np.polyfit(np.log(ts), np.log(P), 1)[0]); res.update(slope=slope, slope_target=2 * k, E298b=bool(abs(slope / (2 * k) - 1) < 0.01))
    # E298a symmetric-sector comparison (E284 method) — symmetric state in orbit basis
    order, creps, child = enumerate_classes(n, set(E0)); cidx = {c: i for i, c in enumerate(order)}
    Cn = len(order); rows, cols, vals = [], [], []
    for c in order:
        for c2, m_ in child[c].items():
            rows.append(cidx[c2]); cols.append(cidx[c]); vals.append(math.sqrt(m_ * child[c2].get(c, 0)))
    Hs = -(1.0 / n) * sp.csr_matrix((vals, (rows, cols)), shape=(Cn, Cn))
    cdisc = np.array([len(comps(n, creps[c])) > 1 for c in order])
    lab = np.array([cidx[canon(n, S.edges(r))] for r in reps])
    c0 = lab[0]; mem = lab == c0; vsym = np.zeros(M); vsym[mem] = np.sqrt(size[mem] / size[mem].sum())
    ps0 = np.zeros(Cn); ps0[c0] = 1.0; dev = 0.0
    for t in TIMES:
        a = expm_multiply(-1j * H * t, vsym.astype(complex)); b = expm_multiply(-1j * Hs * t, ps0.astype(complex))
        dev = max(dev, abs(float(np.sum(np.abs(a[disc])**2)) - float(np.sum(np.abs(b[cdisc])**2))))
    res["sym_sector_match_maxdev"] = dev
    # full labelled check
    if full_check:
        from graph_tools_cp39 import switch_children
        s0 = frozenset(e(a, b) for a, b in E0); L = {s0: 0}; ordr = [s0]; qq = deque([s0]); rr, cc = [], []
        while qq:
            s = qq.popleft(); i = L[s]
            for ch in switch_children(s):
                if ch not in L: L[ch] = len(ordr); ordr.append(ch); qq.append(ch)
                rr.append(L[ch]); cc.append(i)
        HL = -(1.0 / n) * sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(ordr), len(ordr)))
        ldisc = np.array([len(comps(n, s)) > 1 for s in ordr]); pl0 = np.zeros(len(ordr)); pl0[0] = 1; devl = 0.0
        for t in TIMES:
            a = expm_multiply(-1j * H * t, psi0.astype(complex)); b = expm_multiply(-1j * HL * t, pl0.astype(complex))
            devl = max(devl, abs(float(np.sum(np.abs(a[disc])**2)) - float(np.sum(np.abs(b[ldisc])**2))))
        res["full_labelled_states"] = len(ordr); res["full_labelled_match_maxdev"] = devl
    # E298c diagonal ensemble
    w, U = np.linalg.eigh(H.toarray()); c = U.T @ psi0
    blocks = []; i = 0
    while i < M:
        j = i + 1
        while j < M and w[j] - w[j - 1] < 1e-9: j += 1
        blocks.append((i, j)); i = j
    Pbar = 0.0; P0bar = 0.0; Dm = disc.astype(float)
    for (i, j) in blocks:
        v = U[:, i:j] @ c[i:j]; Pbar += float(np.sum(Dm * v * v)); P0bar += float(np.sum(v * v))**2
    Ebar = float(c @ (w * c)); dE = math.sqrt(max(float(c @ (w * w * c)) - Ebar**2, 0))
    diagD = (U * U * Dm[:, None]).sum(0); win = np.abs(w - Ebar) <= dE; Pmc = float(diagD[win].mean())
    W2 = np.zeros(M)
    for (i, j) in blocks: W2 += (U[:, i:j]**2).sum(1)**2 if j - i == 1 else (U[:, i:j]**2).sum(1)**2
    pct = float(np.mean(W2 < P0bar)) * 100
    # symmetric-sector diagonal ensemble from the symmetric start (reference)
    ws, Us = np.linalg.eigh(Hs.toarray()); cs = Us.T @ ps0; Pbar_s = 0.0; i = 0
    while i < Cn:
        j = i + 1
        while j < Cn and ws[j] - ws[j - 1] < 1e-9: j += 1
        v = Us[:, i:j] @ cs[i:j]; Pbar_s += float(np.sum(cdisc * v * v)); i = j
    res.update(Pbar_disc=Pbar, P_mc=Pmc, P0bar=P0bar, P0bar_percentile=pct, Pbar_disc_symmetric_start=Pbar_s, P_inf_labelled=float((size * disc).sum() / size.sum()),
               protection=bool(Pbar < 0.5 * Pmc and pct > 90), degenerate_blocks=int(sum(1 for b in blocks if b[1] - b[0] > 1)), wall_s=time.time() - t0)
    print(json.dumps({k: v for k, v in res.items()}), flush=True)
    return res


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E298")
    ring = lambda N: (N, [e(i, (i + 1) % N) for i in range(N)])
    fams = [("ring8", *ring(8), True), ("cube", *(lambda t: (t[0], sorted(t[1])))(prism(4)), True), ("ring9", *ring(9), False), ("ring10", *ring(10), False)]
    out["families"] = [family(nm, n, E0, fc) for nm, n, E0, fc in fams]
    F = out["families"]
    out["E298a"] = bool(all(f["detailed_balance_maxdev"] < 1e-12 and f["sym_sector_match_maxdev"] < 1e-10 for f in F)
                        and all(f["full_labelled_match_maxdev"] < 1e-10 for f in F if "full_labelled_match_maxdev" in f))
    out["E298b"] = bool(all(f["E298b"] for f in F)); out["E298c_protection_any"] = bool(any(f["protection"] for f in F))
    out["H40_6"] = bool(out["E298b"] and not out["E298c_protection_any"])   # E284b verdict was protection F
    out["infeasible"] = dict(torus3x3_labelled=1024380, ring12_labelled=34944085, prism10_labelled=11180820,
                             note="N ≥ 12 and the 3×3 torus not attempted (labelled spaces too large for this environment)")
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E298_beyond_symmetric.json"), "w"), indent=1, default=float)
    print({k: out[k] for k in ("E298a", "E298b", "E298c_protection_any", "H40_6", "wall_s")}, flush=True)
