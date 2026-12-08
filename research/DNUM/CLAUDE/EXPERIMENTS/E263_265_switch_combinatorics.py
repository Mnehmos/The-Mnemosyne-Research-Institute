"""
CLAUDE-DNUM E263–E265 — exact switch fragmentation counts, normalised short-time fragmentation, low-density degeneracy
(CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012, before this run).
Independent implementation: labeled 2-regular graphs as edge sets; a 2-switch removes two vertex-disjoint edges {a,b},{c,d} and adds
{a,c},{b,d} or {a,d},{b,c} if both are absent (result simple). Each target arises from exactly one switch, so A_sw is 0/1.
Output: DATA/E263_265_switch_combinatorics.json
"""
import json, os, math, sys, time, itertools
from fractions import Fraction
from collections import Counter, defaultdict
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def ring(N): return frozenset((i, (i + 1) % N) if i < (i + 1) % N else ((i + 1) % N, i) for i in range(N))
def e(a, b): return (a, b) if a < b else (b, a)


def switches(E):
    El = sorted(E)
    for i in range(len(El)):
        a, b = El[i]
        for j in range(i + 1, len(El)):
            c, d = El[j]
            if len({a, b, c, d}) < 4: continue
            for n1, n2 in ((e(a, c), e(b, d)), (e(a, d), e(b, c))):
                if n1 in E or n2 in E: continue
                yield (E - {El[i], El[j]}) | {n1, n2}


def components(E, N):
    adj = defaultdict(list)
    for a, b in E: adj[a].append(b); adj[b].append(a)
    seen = [False] * N; out = []
    for s in range(N):
        if seen[s]: continue
        st = [s]; seen[s] = True; n = 0
        while st:
            u = st.pop(); n += 1
            for w in adj[u]:
                if not seen[w]: seen[w] = True; st.append(w)
        out.append(n)
    return sorted(out)


def S_formula(N, L): return N * (N - 2 * L + 1) // 2


def random_2reg(N, rng):
    while True:                                   # random cycle partition with parts >= 3, then random labels
        parts = []; r = N
        while r > 0:
            if r < 6: parts.append(r); break
            k = int(rng.integers(3, r - 2)) if r - 3 >= 3 else r
            parts.append(k); r -= k
        if min(parts) >= 3: break
    perm = rng.permutation(N); E = set(); p = 0
    for l in parts:
        cyc = perm[p:p + l]; p += l
        for i in range(l): E.add(e(int(cyc[i]), int(cyc[(i + 1) % l])))
    return frozenset(E), parts


def e263():
    out = {}
    ok = True; tab = []
    for N in range(6, 41):
        cnt = Counter()
        G = ring(N)
        for H in switches(G):
            cnt[tuple(components(H, N))] += 1
        for L in range(3, N // 2 + 1):
            S = sum(v for k, v in cnt.items() if len(k) >= 2 and min(k) >= L)
            if S != S_formula(N, L): ok = False
            if N in (8, 12, 16, 20, 40): tab.append((N, L, S, S_formula(N, L)))
        micro = sum(v for k, v in cnt.items() if len(k) >= 2 and min(k) <= 4)
        ncyc = sum(v for k, v in cnt.items() if len(k) == 1)
        if N in (8, 12, 16, 20, 40):
            out.setdefault("census", []).append(dict(N=N, degree=sum(cnt.values()), stays_one_cycle=ncyc, micro_children=micro,
                                                       micro_formula=sum((N // 2 if 2 * d == N else N) for d in (3, 4) if N - d >= d),
                                                       macro_alpha_quarter=S_formula(N, math.ceil(N / 4))))
    out["E263a"] = ok; out["table"] = tab
    # E263b: general partitions — macroscopic split count from G with child parts >= L
    rng = np.random.default_rng(263); okb = True; nchk = 0
    for _ in range(200):
        N = int(rng.integers(6, 31)); G, parts = random_2reg(N, rng); comp0 = components(G, N)
        L = int(rng.integers(3, max(4, N // 2 + 1)))
        brute_split = 0; brute_merge = 0
        for H in switches(G):
            c = components(H, N)
            if len(c) == len(comp0) + 1:
                new = sorted((Counter(c) - Counter(comp0)).elements())
                if len(new) == 2 and min(new) >= L: brute_split += 1
            elif len(c) == len(comp0) - 1: brute_merge += 1
        f_split = sum(l * (l - 2 * L + 1) // 2 for l in comp0 if l >= 2 * L)
        f_merge = sum(2 * comp0[i] * comp0[j] for i in range(len(comp0)) for j in range(i + 1, len(comp0)))
        nchk += 1
        if brute_split != f_split or brute_merge != f_merge: okb = False; print("E263b mismatch", comp0, L, brute_split, f_split, brute_merge, f_merge)
    out["E263b"] = okb; out["E263b_checked"] = nchk
    return out


def labeled_space(N):
    G0 = ring(N); idx = {G0: 0}; order = [G0]; rows = []; cols = []; q = 0
    while q < len(order):
        G = order[q]
        for H in switches(G):
            j = idx.get(H)
            if j is None: j = len(order); idx[H] = j; order.append(H)
            rows.append(j); cols.append(q)
        q += 1
    n = len(order); A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return order, A


def e264():
    out = {}; rows = []
    for N in (6, 7, 8, 9):
        t0 = time.time(); order, A = labeled_space(N); n = A.shape[0]
        comps = [components(G, N) for G in order]; L = 3
        split = np.array([len(c) >= 2 and min(c) >= L for c in comps]); conn = np.array([len(c) == 1 for c in comps])
        K0 = 1.0; H = (-K0 / N) * A.astype(complex)
        psi0 = np.zeros(n, complex); psi0[0] = 1
        sym = abs(A - A.T).sum()
        tt = 1e-3; ps = expm_multiply(-1j * H, psi0, start=0, stop=tt, num=2, endpoint=True)[-1]
        P = float(np.sum(np.abs(ps[split])**2)); coef = P / tt**2; pred = K0**2 * S_formula(N, L) / N**2
        ts = np.linspace(0, 10, 201); traj = expm_multiply(-1j * H, psi0, start=0, stop=10, num=201, endpoint=True)
        Pt = np.sum(np.abs(traj[:, split])**2, axis=1); Pc = np.sum(np.abs(traj[:, conn])**2, axis=1)
        dev = np.abs(Pt[1:] - pred * ts[1:]**2) / (pred * ts[1:]**2); fail = float(ts[1:][np.argmax(dev > 0.1)]) if np.any(dev > 0.1) else None
        rows.append(dict(N=N, dim=n, symmetric=bool(sym == 0), coef=coef, pred=pred, rel=abs(coef - pred) / pred, t_10pct=fail,
                         P_split_t=[(float(a), float(b), float(c)) for a, b, c in zip(ts[::10], Pt[::10], Pc[::10])],
                         P_split_late_mean=float(Pt[100:].mean()), P_conn_late_mean=float(Pc[100:].mean()),
                         P_split_uniform=float(split.mean()), P_conn_uniform=float(conn.mean()), sec=time.time() - t0))
        print("E264", N, n, coef, pred, fail, flush=True)
    out["exact"] = rows; out["E264a"] = bool(all(r["rel"] < 1e-5 and r["symmetric"] for r in rows))
    # E264b: limit sequence
    seq = [(N, S_formula(N, max(3, N // 4)) / N**2) for N in (16, 64, 256, 1024, 4096, 10**5, 10**6)]
    out["limit_seq"] = seq; out["E264b"] = bool(abs(seq[-1][1] - 0.25) < 1e-5)
    out["limit_note"] = "N | 4: S(N,N/4)/N^2 = (N/2+1)/(2N) = 1/4 + 1/(2N) exactly"
    # E264c: remainder bound ingredients ||A C_N||^2 = deg, ||A^2 C_N||
    rem = []
    for N in list(range(6, 21)) + [24, 28, 32]:
        t0 = time.time(); G = ring(N); cnt = Counter(); deg = 0
        for H1 in switches(G):
            deg += 1
            for H2 in switches(H1): cnt[H2] += 1
        n2 = math.sqrt(sum(v * v for v in cnt.values()))
        rem.append(dict(N=N, deg=deg, normA2=n2, normA2_over_N2=n2 / N**2, sqrtS_over_N=math.sqrt(S_formula(N, 3)) / N, sec=time.time() - t0))
        print("E264c", N, deg, n2 / N**2, flush=True)
    out["remainder"] = rem
    r20 = [r["normA2_over_N2"] for r in rem if r["N"] >= 20]
    out["E264c"] = bool((max(r20) - min(r20)) / np.mean(r20) < 0.05)
    out["E264c_bound"] = "|sqrt(P_split) - t K0 sqrt(S)/N| <= (t^2/2) K0^2 ||A^2 C_N||/N^2 (Taylor remainder of e^{-iHt}, projector norm 1)"
    return out


def E_cyc(l, k):
    if k == 0 or k == l: return 0.0
    return -2 * math.sin(math.pi * k / l) / math.sin(math.pi / l)


def gf_D(m, s):
    c = [0] * (s + 1); c[0] = 1
    for j in range(1, m + 1):
        for x in range(j, s + 1): c[x] += c[x - j]
    for l in range(3, s + 1):
        for x in range(l, s + 1): c[x] += c[x - l]
    return c[s]


def multisets(N, m, minpair=(3, 0)):
    """all multisets of (l,k) pairs, l>=3, 0<=k<=l, sum l = N, sum k = m, generated in nondecreasing pair order"""
    if N == 0:
        if m == 0: yield ()
        return
    l0, k0 = minpair
    for l in range(l0, N + 1):
        if N - l != 0 and N - l < 3: continue
        for k in range(k0 if l == l0 else 0, min(l, m) + 1):
            for rest in multisets(N - l, m - k, (l, k)):
                yield ((l, k),) + rest


def e265():
    out = {}; ok = True; okuniq = True; rows = []
    for N in range(3, 31):
        for m in range(1, N // 3 + 1):
            best = None; cnt = 0
            for ms in multisets(N, m):
                E = sum(E_cyc(l, k) for l, k in ms)
                if best is None or E < best - 1e-9: best, cnt = E, 1
                elif abs(E - best) < 1e-9: cnt += 1
            s = N - 3 * m; D = gf_D(m, s)
            if abs(best + 2 * m) > 1e-9 or cnt != D: ok = False; print("E265a mismatch", N, m, best, cnt, D)
            uniq = (s in (0, 1)) or (m == 1 and s == 2)
            if (D == 1) != uniq: okuniq = False; print("E265b", N, m, D)
            rows.append((N, m, s, cnt, D))
    out["E265a"] = ok; out["E265b"] = okuniq; out["table_small"] = [r for r in rows if r[0] <= 12]
    out["E265a_cases"] = len(rows)
    # E265c: labeled exact diagonalisation of hard-core bosons at K = 0 (independent of the free-fermion formula)
    def egf_coeffs(N):
        C = [Fraction(0)] * (N + 1); P = [Fraction(0)] * (N + 1)
        for l in range(3, N + 1): C[l] = Fraction(1, 2 * l); P[l] = Fraction(1, 2)
        return C, P
    def mul(a, b, N):
        c = [Fraction(0)] * (N + 1)
        for i, x in enumerate(a):
            if x == 0: continue
            for j in range(0, N + 1 - i):
                if b[j]: c[i + j] += x * b[j]
        return c
    def expser(a, N):
        r = [Fraction(0)] * (N + 1); r[0] = Fraction(1); term = r[:]
        for k in range(1, N + 1):
            term = [x / k for x in mul(term, a, N)]; r = [x + y for x, y in zip(r, term)]
        return r
    def egf_count(N, m, P_or_C):
        C, P = egf_coeffs(N); base = P if P_or_C == "P" else C
        pw = [Fraction(0)] * (N + 1); pw[0] = Fraction(1)
        for _ in range(m): pw = mul(pw, base, N)
        tot = mul([x / math.factorial(m) for x in pw], expser(C, N), N)
        return int(tot[N] * math.factorial(N))
    def partitions3(N, mn=3):
        if N == 0: yield (); return
        for l in range(mn, N + 1):
            if N - l == 0 or N - l >= l:
                for r in partitions3(N - l, l): yield (l,) + r
    def hcb_spectrum(cycles, m):
        N = sum(cycles); adj = [[] for _ in range(N)]; p = 0
        for l in cycles:
            for i in range(l): a, b = p + i, p + (i + 1) % l; adj[a].append(b); adj[b].append(a)
            p += l
        states = list(itertools.combinations(range(N), m)); ix = {s: i for i, s in enumerate(states)}
        H = np.zeros((len(states), len(states)))
        for i, st in enumerate(states):
            S = set(st)
            for u in st:
                for w in adj[u]:
                    if w not in S: H[ix[tuple(sorted((S - {u}) | {w}))], i] -= 1.0
        ev, U = np.linalg.eigh(H); return ev, U, states, adj
    def aut_generators(cycles):
        N = sum(cycles); gens = []; p = 0; starts = []
        for l in cycles:
            rot = list(range(N)); ref = list(range(N))
            for i in range(l): rot[p + i] = p + (i + 1) % l; ref[p + i] = p + (-i) % l
            gens += [rot, ref]; starts.append(p); p += l
        for a in range(len(cycles) - 1):
            if cycles[a] == cycles[a + 1]:
                sw = list(range(N)); l = cycles[a]
                for i in range(l): sw[starts[a] + i] = starts[a + 1] + i; sw[starts[a + 1] + i] = starts[a] + i
                gens.append(sw)
        return gens
    rows_c = []; okc = True
    for N in range(3, 10):
        for m in range(1, N // 3 + 1):
            lab_q = 0; lab_conf = 0; sym = 0
            for cyc in partitions3(N):
                orbit = math.factorial(N)
                for l, mult in Counter(cyc).items(): orbit //= (2 * l)**mult * math.factorial(mult)
                ev, U, states, adj = hcb_spectrum(cyc, m)
                g = ev < -2 * m + 1e-9
                if ev.min() < -2 * m - 1e-9: okc = False
                ng = int(g.sum()); lab_q += orbit * ng
                if ng:
                    Ug = U[:, g]; supp = np.sum(Ug * Ug, axis=1) > 1e-12; lab_conf += orbit * int(supp.sum())
                    ix = {s: i for i, s in enumerate(states)}; blocks = []
                    for perm in aut_generators(cyc):
                        Pm = np.zeros((len(states), len(states)))
                        for i, st in enumerate(states): Pm[ix[tuple(sorted(perm[u] for u in st))], i] = 1
                        blocks.append(Ug.T @ Pm @ Ug - np.eye(ng))
                    Mx = np.vstack(blocks); sv = np.linalg.svd(Mx, compute_uv=False)
                    sym += ng - int(np.sum(sv > 1e-8))
            s = N - 3 * m
            r = dict(N=N, m=m, multisets_D=gf_D(m, s), symmetric_sector_ground_dim=sym, labeled_quantum=lab_q,
                     labeled_quantum_egf=egf_count(N, m, "C"), labeled_configs=lab_conf, labeled_configs_egf=egf_count(N, m, "P"))
            if not (r["multisets_D"] == sym and lab_q == r["labeled_quantum_egf"] and lab_conf == r["labeled_configs_egf"]): okc = False
            rows_c.append(r)
    out["E265c"] = okc; out["E265c_table"] = rows_c
    # E265d: hull
    pts = [(0.0, 0.0, 1, 0)] + [(k / l, E_cyc(l, k) / l, l, k) for l in range(3, 2001) for k in range(1, l + 1)]
    pts.sort()
    hull = []
    for p in pts:
        while len(hull) >= 2 and (hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1]) - (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0]) <= 1e-15:
            hull.pop()
        hull.append(p)
    verts = [(round(h[0], 12), h[1], h[2], h[3]) for h in hull]
    expect = [(0.0, 0.0), (1 / 3, -2 / 3), (0.5, -1 / math.sqrt(2)), (2 / 3, -2 / 3), (1.0, 0.0)]
    # collapse collinear duplicates (same rho) keep lowest
    vx = []
    for v in verts:
        if vx and abs(vx[-1][0] - v[0]) < 1e-12: continue
        vx.append(v)
    out["hull_vertices"] = vx
    okd = len(vx) == 5 and all(abs(a[0] - b[0]) < 1e-12 and abs(a[1] - b[1]) < 1e-12 for a, b in zip(vx, expect))
    # analytic tail l > 2000: e(l,k) >= -2 sin(pi rho)/(2000 sin(pi/2000)); check margin above hull on a fine rho grid
    c = 2 / (2000 * math.sin(math.pi / 2000)); rr = np.linspace(1 / 3, 2 / 3, 200001)
    hullf = np.interp(rr, [1 / 3, 0.5, 2 / 3], [-2 / 3, -1 / math.sqrt(2), -2 / 3]); tail = -c * np.sin(np.pi * rr)
    out["tail_min_margin"] = float(np.min(tail - hullf)); okd = okd and out["tail_min_margin"] > 0
    # also rho in [0,1/3]: tail -c sin(pi rho) >= -2 rho ? (sin x <= x so c sin(pi rho) <= c pi rho < 2 rho iff c*pi < 2... c*pi ~ 2.0000)
    out["E265d"] = bool(okd)   # rho <= 1/3 (and >= 2/3 by particle-hole) is covered for all l by the exact inequality (i)
    out["E265d_proof"] = ("e(l,k) = -2 sin(pi k/l)/(l sin(pi/l)). (i) rho<=1/3: sin(pi rho) <= ... |sin(k x)| <= k sin x for x = pi/l gives "
                          "e >= -2k/l = -2 rho (equality iff k = 1). (ii) l sin(pi/l) is increasing in l, so for l >= l0 e >= -2 sin(pi rho)/(l0 sin(pi/l0)); "
                          "l <= 2000 enumerated exactly; l > 2000 covered by the bound with positive margin. Particle-hole E(l,k) = E(l,l-k).")
    return out


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E263-E265")
    out["E263"] = e263(); print("E263", out["E263"]["E263a"], out["E263"]["E263b"], flush=True)
    out["E265"] = e265(); print("E265", {k: v for k, v in out["E265"].items() if k.startswith("E265")}, out["E265"]["hull_vertices"], flush=True)
    out["E264"] = e264(); print("E264", out["E264"]["E264a"], out["E264"]["E264b"], out["E264"]["E264c"], flush=True)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E263_265_switch_combinatorics.json"), "w"), indent=1)
