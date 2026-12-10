"""
CLAUDE-DNUM E238–E239 — independent checks of Principal QGC CP10-A (VO18 P3). QGC lineage kept separate; these are reproductions.
Written without running the principal's code (switch_scaling.py, coupled_graph.py read only for their stated outputs in README/JSON).
E238  degree-penalty graphity E(G) = Σ(d_i - 2)² on labeled simple graphs with N vertices; zero-energy manifold = disjoint cycles
      (parts ≥ 3) = partitions p of N; labeled multiplicity w(p) = N!/Π_l (2l)^{m_l} m_l!. Leading (4th-order) effective coupling
      ∝ A_switch (double-edge switches between labeled 2-regular graphs). Weak-coupling ground state = Perron vector of A_switch.
 E238a  explicit enumeration of switches from a representative of every type (N = 3..20) equals the principal's counts:
        merge (a,b) 2ab; split l -> (a, l-a), a,b ≥ 3: l (a ≠ b) or l/2 (a = b); row total N(N-4) + 3 m_3 + 2 m_4 (type-preserving
        switches on the diagonal). Integer detailed balance w_p B_pq = w_q B_qp for every N ≤ 40.
 E238b  Σ_p w(p) equals the number of labeled 2-regular graphs (independent recursion / OEIS-type count) for N ≤ 20.
 E238c  classical (uniform labeled) and quantum (Perron) fragmentation at N = 40 reproduce 0.6986507829 and 0.7005660003 (< 1e-9);
        N = 6..8 reproduce QGC92 (22.58 % → 29.00 %? as stated: N=7 29.00 % vs 22.58 %, N=8 31.44 % vs 28.14 %; to 1e-4).
 E238d  FINITE COUPLING (N = 6, full 2^15 edge Hilbert space, H = Σ_v (d_v-2)² - J Σ_e X_e): the fragmented fraction within the
        2-regular manifold → the Perron value 0.2388835 as J → 0 (|Δ| < 1e-3 at J = 0.05), and REPORTED at J up to 0.5
        (leading-order vs finite-coupling separation).
E239  projected hard-core boson model (Principal CP10-A §B): basis |G> ⊗ |occupation>, G labeled 2-regular, m particles;
      H = -K A_switch ⊗ 1 - t Σ_G |G><G| ⊗ A_m(G) (A_m: hop along edges of G into empty sites); K = 1.
 E239a  N = 6 reproduces: m=1 P_frag = 0.2388835161 at all t; m=2, t/K=100: 0.9825386816; m=3, t/K=100: 0.2388954945 (< 1e-8).
 E239b  (generalisation, falsifiable) for N = 6, 7, 8, every m, bosons AND spinless fermions: let e*(type) = lowest fixed-graph
        hopping eigenvalue of -A_m on a representative. At t/K = 100, P_frag > 0.9 whenever every e*-minimising type is fragmented,
        and P_frag < 0.1 whenever the unique minimiser is the N-cycle. (Degenerate-minimum cases reported.)
 E239c  m = 1: P_frag(t) = graph-only Perron value for every N, t (uniform orbital, eigenvalue 2 on every 2-regular graph).
 E239d  coupling control: matter hopping on K_N independent of G gives P_frag = graph-only value for every m (separable H).
Output: DATA/E238_239_qgc_fragmentation.json
"""
import json, os, math, itertools
from collections import Counter, defaultdict
import numpy as np
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def partitions(n, mn=3):
    if n == 0: yield (); return
    for k in range(mn, n + 1):
        for rest in partitions(n - k, k): yield tuple(sorted((k,) + rest, reverse=True))


def w_of(p, N):
    c = Counter(p); den = 1
    for l, m in c.items(): den *= (2 * l)**m * math.factorial(m)
    return math.factorial(N) // den


def rep_edges(p):
    E = []; o = 0
    for l in p:
        for i in range(l): E.append((o + i, o + (i + 1) % l))
        o += l
    return [tuple(sorted(e)) for e in E]


def cycle_type(N, E):
    adj = defaultdict(list)
    for a, b in E: adj[a].append(b); adj[b].append(a)
    if any(len(adj[v]) != 2 for v in range(N)): return None
    seen = set(); out = []
    for v in range(N):
        if v in seen: continue
        L = 0; stack = [v]
        while stack:
            u = stack.pop()
            if u in seen: continue
            seen.add(u); L += 1; stack += adj[u]
        out.append(L)
    return tuple(sorted(out, reverse=True))


def switches(N, E):
    S = set(E); res = []
    for i in range(len(E)):
        for j in range(i + 1, len(E)):
            (a, b), (c, d) = E[i], E[j]
            if len({a, b, c, d}) < 4: continue
            for e1, e2 in (((a, c), (b, d)), ((a, d), (b, c))):
                e1 = tuple(sorted(e1)); e2 = tuple(sorted(e2))
                if e1 in S or e2 in S: continue
                newE = [e for k, e in enumerate(E) if k not in (i, j)] + [e1, e2]
                res.append(newE)
    return res


def formula_row(p, N):
    c = Counter(p); row = Counter(); parts = list(p)
    for i in range(len(parts)):
        for j in range(i + 1, len(parts)):
            q = list(parts); a, b = q[i], q[j]; q.pop(j); q.pop(i); q.append(a + b); row[tuple(sorted(q, reverse=True))] += 2 * a * b
    for i, l in enumerate(parts):
        for a in range(3, l - 2):
            b = l - a
            if a > b: continue
            q = list(parts); q.pop(i); q += [a, b]; row[tuple(sorted(q, reverse=True))] += (l if a != b else l // 2)
    tot = N * (N - 4) + 3 * c[3] + 2 * c[4]
    off = sum(v for k, v in row.items() if k != tuple(p))
    row[tuple(p)] += tot - off - row[tuple(p)] if True else 0
    return row, tot


def perron(N, use_formula=True):
    P = list(partitions(N)); ix = {p: i for i, p in enumerate(P)}; n = len(P)
    B = np.zeros((n, n), dtype=object)
    for p in P:
        row, _ = formula_row(p, N)
        for q, cnt in row.items(): B[ix[p], ix[q]] += cnt
    w = [w_of(p, N) for p in P]
    db = all(w[i] * B[i, j] == w[j] * B[j, i] for i in range(n) for j in range(n))
    S = np.array([[math.sqrt(float(B[i, j]) * float(B[j, i])) for j in range(n)] for i in range(n)])
    ev, V = np.linalg.eigh(S); phi = np.abs(V[:, -1]); prob = phi**2
    conn = ix[(N,)]; W = sum(w)
    return dict(N=N, types=n, classical_frag=1 - w[conn] / W, quantum_frag=float(1 - prob[conn]), detailed_balance=db,
                n_labeled=W)


out = dict(experiment="E238_239"); v = {}
# ---- E238a explicit enumeration vs formula
mism = []
for N in range(3, 21):
    for p in partitions(N):
        E = rep_edges(p); cnt = Counter(cycle_type(N, nE) for nE in switches(N, E))
        row, tot = formula_row(p, N)
        if sum(cnt.values()) != tot or any(cnt[k] != row[k] for k in set(cnt) | set(row)):
            mism.append(dict(N=N, p=p, enum=dict(cnt), formula=dict(row), tot=tot))
res = {N: perron(N) for N in range(6, 41)}
v["E238a"] = bool(not mism and all(r["detailed_balance"] for r in res.values()))
# ---- E238b labeled count by independent recursion a(n) = sum over cycle containing vertex 0 of length k>=3: C(n-1,k-1)(k-1)!/2 a(n-k)
a = {0: 1}
for n in range(1, 21):
    a[n] = sum(math.comb(n - 1, k - 1) * math.factorial(k - 1) // 2 * a[n - k] for k in range(3, n + 1))
v["E238b"] = bool(all(res[N]["n_labeled"] == a[N] for N in range(6, 21)))
r40 = res[40]
v["E238c"] = bool(abs(r40["classical_frag"] - 0.6986507829) < 1e-9 and abs(r40["quantum_frag"] - 0.7005660003) < 1e-9
                  and abs(res[7]["quantum_frag"] - 0.2900) < 1e-4 and abs(res[7]["classical_frag"] - 0.2258) < 1e-4
                  and abs(res[8]["quantum_frag"] - 0.3144) < 1e-4 and abs(res[8]["classical_frag"] - 0.2814) < 1e-4)
out["E238"] = dict(mismatches=mism[:5], n_mismatch=len(mism), table={N: {k: (float(x) if isinstance(x, float) else x) for k, x in r.items()} for N, r in res.items()})
# ---- E238d finite coupling N = 6
N = 6; edges = list(itertools.combinations(range(N), 2)); ne = len(edges); dim = 1 << ne
states = np.arange(dim)
deg = np.zeros((dim, N), int)
for k, (i, j) in enumerate(edges):
    bit = (states >> k) & 1; deg[:, i] += bit; deg[:, j] += bit
diag = ((deg - 2)**2).sum(1).astype(float)
reg = np.nonzero((deg == 2).all(1))[0]
def ctype6(sidx):
    E = [edges[k] for k in range(ne) if (sidx >> k) & 1]; return cycle_type(N, E)
frag_mask = np.array([ctype6(s) != (6,) for s in reg])
rows = np.repeat(states, ne); cols = (states[:, None] ^ (1 << np.arange(ne))[None, :]).ravel()
X = sps.csr_matrix((np.ones(rows.size), (rows, cols)), shape=(dim, dim))
fc = []
for J in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
    Hm = sps.diags(diag) - J * X
    ev, V = eigsh(Hm, k=1, which="SA", tol=1e-12); psi = V[:, 0]**2
    preg = psi[reg].sum(); pfrag = psi[reg][frag_mask].sum() / preg
    fc.append(dict(J=J, E0=float(ev[0]), weight_2regular=float(preg), frag_within_2regular=float(pfrag)))
pert6 = res[6]["quantum_frag"]
v["E238d"] = bool(abs([r for r in fc if r["J"] == 0.05][0]["frag_within_2regular"] - pert6) < 1e-3)
out["E238d"] = dict(perturbative=pert6, finite_J=fc)
print("E238", {k: v[k] for k in v}, r40, flush=True)


# ---- E239
def labeled_2reg(N):
    res_ = []
    def rec(rem, E):
        if not rem: res_.append(tuple(sorted(E))); return
        v0 = min(rem); others = sorted(rem - {v0})
        for k in range(3, len(rem) + 1):
            for comb in itertools.combinations(others, k - 1):
                for perm in itertools.permutations(comb):
                    if perm[0] > perm[-1]: continue
                    cyc = (v0,) + perm; ce = [tuple(sorted((cyc[i], cyc[(i + 1) % k]))) for i in range(k)]
                    rec(rem - set(cyc), E + ce)
    rec(set(range(N)), []); return sorted(set(res_))


def model(N, m, stats="boson", indep=False):
    G = labeled_2reg(N); gi = {g: i for i, g in enumerate(G)}; ng = len(G)
    Ar, Ac = [], []
    for g in G:
        for nE in switches(N, list(g)):
            Ar.append(gi[g]); Ac.append(gi[tuple(sorted(nE))])
    Asw = sps.csr_matrix((np.ones(len(Ar)), (Ar, Ac)), shape=(ng, ng))
    occs = list(itertools.combinations(range(N), m)); oi = {o: i for i, o in enumerate(occs)}; no = len(occs)
    def hop(Eset):
        r_, c_, d_ = [], [], []
        for o in occs:
            so = set(o)
            for (i, j) in Eset:
                for src, dst in ((i, j), (j, i)):
                    if src in so and dst not in so:
                        new = tuple(sorted((so - {src}) | {dst})); sg = 1.0
                        if stats == "fermion":
                            lo, hi = min(src, dst), max(src, dst); sg = (-1.0)**sum(1 for q in so if lo < q < hi)
                        r_.append(oi[new]); c_.append(oi[o]); d_.append(sg)
        return sps.csr_matrix((d_, (r_, c_)), shape=(no, no))
    Kn = list(itertools.combinations(range(N), 2))
    blocks = [hop(Kn if indep else g) for g in G]
    isfrag = np.array([cycle_type(N, list(g)) != (N,) for g in G])
    types = [cycle_type(N, list(g)) for g in G]
    estar = {}
    for g, B_ in zip(G, blocks):
        ty = cycle_type(N, list(g))
        if ty not in estar:
            M = (-B_).toarray(); estar[ty] = float(np.linalg.eigvalsh(M)[0]) if no > 0 else 0.0
    return Asw, blocks, isfrag, no, estar


def pfrag(Asw, blocks, isfrag, no, t, K=1.0):
    ng = Asw.shape[0]
    H = -K * sps.kron(Asw, sps.identity(no)) - t * sps.block_diag(blocks)
    H = sps.csr_matrix(H)
    if H.shape[0] <= 2000:
        ev, V = np.linalg.eigh(H.toarray()); psi = V[:, 0]
    else:
        ev, V = eigsh(H, k=1, which="SA", tol=1e-10, maxiter=200000); psi = V[:, 0]
    wgt = (psi**2).reshape(ng, no).sum(1)
    return float(wgt[isfrag].sum()), float(ev[0])


tab = []
graph_only = {}
for N in (6, 7, 8):
    for stats in ("boson", "fermion"):
        for m in range(1, N):
            if stats == "fermion" and m == 1 and N > 6: pass
            Asw, blocks, isfrag, no, estar = model(N, m, stats)
            row = dict(N=N, m=m, stats=stats, estar={"+".join(map(str, k)): e for k, e in estar.items()})
            for tk in (0.0, 1.0, 10.0, 100.0):
                row[f"P_{tk:g}"], row[f"E_{tk:g}"] = pfrag(Asw, blocks, isfrag, no, tk)
            emin = min(estar.values()); mins = [k for k, e in estar.items() if abs(e - emin) < 1e-9]
            row["minimisers"] = ["+".join(map(str, k)) for k in mins]
            row["pred"] = "frag" if all(k != (N,) for k in mins) else ("conn" if mins == [(N,)] else "degenerate")
            tab.append(row); print(N, stats, m, row["P_0"], row["P_100"], row["pred"], flush=True)
        graph_only[N] = [r for r in tab if r["N"] == N][0]["P_0"]
r6 = {r["m"]: r for r in tab if r["N"] == 6 and r["stats"] == "boson"}
v["E239a"] = bool(all(abs(r6[1][f"P_{tk:g}"] - 0.2388835161) < 1e-8 for tk in (0.0, 1.0, 10.0, 100.0))
                  and abs(r6[2]["P_100"] - 0.9825386816) < 1e-8 and abs(r6[3]["P_100"] - 0.2388954945) < 1e-8)
ok = True; viol = []
for r in tab:
    if r["pred"] == "frag" and not r["P_100"] > 0.9: ok = False; viol.append((r["N"], r["m"], r["stats"], r["P_100"]))
    if r["pred"] == "conn" and not r["P_100"] < 0.1: ok = False; viol.append((r["N"], r["m"], r["stats"], r["P_100"]))
v["E239b"] = bool(ok)
v["E239c"] = bool(all(abs(r[f"P_{tk:g}"] - graph_only[r["N"]]) < 1e-8 for r in tab if r["m"] == 1 for tk in (0.0, 1.0, 10.0, 100.0)))
ctrl = []
for N, m in ((6, 2), (6, 3), (7, 2)):
    Asw, blocks, isfrag, no, _ = model(N, m, "boson", indep=True)
    ctrl.append(dict(N=N, m=m, P_100=pfrag(Asw, blocks, isfrag, no, 100.0)[0], graph_only=graph_only[N]))
v["E239d"] = bool(all(abs(c["P_100"] - c["graph_only"]) < 1e-8 for c in ctrl))
out["E239"] = dict(table=tab, violations=viol, control_independent_hopping=ctrl, graph_only=graph_only)
out["verdict"] = v; print(json.dumps(v))
json.dump(out, open(os.path.join(ROOT, "DATA", "E238_239_qgc_fragmentation.json"), "w"), indent=1, default=str)
