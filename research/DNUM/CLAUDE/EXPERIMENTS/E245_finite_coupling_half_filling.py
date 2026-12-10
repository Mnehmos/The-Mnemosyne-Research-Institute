"""
CLAUDE-DNUM E245 — finite geometric coupling at half filling (CP36; registered in CLAUDE/VALIDATION/CP36_preregistration.md,
commit b753256, before this run). Model = E239 projected model H = −K A_switch ⊗ 1 − t Σ_G |G><G| ⊗ A_m(G), K = 1, m = N/2.
Bosonic H has non-positive off-diagonal elements in the (G, occupation) basis and commutes with S_N ⇒ its ground state is the
symmetric Perron vector ⇒ exact reduction to S_N orbits. Orbit = multiset of binary bracelets (each cycle's occupation pattern up
to rotation/reflection). Reduced matrix: −(K B^sw + t B^hop) symmetrised as sqrt(B_pq B_qp) (detailed balance |p| B_pq = |q| B_qp).
 E245a  N = 8: orbit reduction = full 245 490-dim ground state (E_0, P(all-squares)) to < 1e-8 at t/K ∈ {1, 10}.
 E245b  t/K = 100: P(all-squares) > 0.9 for N = 8, 12 (16 if tractable).
 E245c  crossover t*/K (P(all-squares) = 0.5) increases with N: t*(12)/t*(8) > 1.5.
 E245d  REPORTED: fermions N = 8, m = 4 (full space) P(all-squares), P(connected) at t/K ∈ {1, 10, 100}.
Output: DATA/E245_finite_coupling_half_filling.json
"""
import json, os, math, itertools, sys, time
from collections import defaultdict, Counter
import numpy as np
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


# ---------- orbit (symmetric-sector) reduction
def bracelet(occ):
    l = len(occ); best = None
    for seq in (occ, occ[::-1]):
        for r in range(l):
            c = seq[r:] + seq[:r]
            if best is None or c < best: best = c
    return best


def canon(cycles_occ):
    return tuple(sorted(bracelet(tuple(o)) for o in cycles_occ))


def rep(state):
    """representative: vertices numbered consecutively along each cycle; returns edges list and occupation array"""
    E = []; occ = []; o = 0
    for br in state:
        l = len(br)
        for i in range(l): E.append((o + i, o + (i + 1) % l))
        occ += list(br); o += l
    return E, occ


def decompose(N, E, occ):
    adj = defaultdict(list)
    for a, b in E: adj[a].append(b); adj[b].append(a)
    seen = [False] * N; res = []
    for v0 in range(N):
        if seen[v0]: continue
        cyc = [v0]; seen[v0] = True; prev, cur = v0, adj[v0][0]
        while cur != v0:
            cyc.append(cur); seen[cur] = True; nx = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]; prev, cur = cur, nx
        res.append([occ[u] for u in cyc])
    return canon(res)


def transitions(N, state):
    E, occ = rep(state); S = set(tuple(sorted(e)) for e in E); sw = Counter(); hp = Counter()
    Es = [tuple(sorted(e)) for e in E]
    for i in range(len(Es)):
        for j in range(i + 1, len(Es)):
            (a, b), (c, d) = Es[i], Es[j]
            if len({a, b, c, d}) < 4: continue
            for e1, e2 in (((a, c), (b, d)), ((a, d), (b, c))):
                e1 = tuple(sorted(e1)); e2 = tuple(sorted(e2))
                if e1 in S or e2 in S: continue
                nE = [e for k, e in enumerate(Es) if k not in (i, j)] + [e1, e2]
                sw[decompose(N, nE, occ)] += 1
    for (a, b) in Es:
        if occ[a] != occ[b]:
            o2 = list(occ); o2[a], o2[b] = o2[b], o2[a]; hp[decompose(N, Es, o2)] += 1
    return sw, hp


def orbit_model(N, m):
    start = canon([[1] * m + [0] * (N - m)])
    idx = {start: 0}; order = [start]; rows = []; k = 0
    while k < len(order):
        st = order[k]; sw, hp = transitions(N, st); rows.append((sw, hp))
        for q in list(sw) + list(hp):
            if q not in idx: idx[q] = len(order); order.append(q)
        k += 1
    n = len(order); Bs = sps.lil_matrix((n, n)); Bh = sps.lil_matrix((n, n))
    for p, (sw, hp) in enumerate(rows):
        for q, c in sw.items(): Bs[p, idx[q]] = c
        for q, c in hp.items(): Bh[p, idx[q]] = c
    Bs = Bs.tocsr(); Bh = Bh.tocsr()
    return order, symm(Bs), symm(Bh)


def symm(B):
    B = B.tocoo(); d = dict(((i, j), v) for i, j, v in zip(B.row, B.col, B.data))
    r, c, v = [], [], []
    for (i, j), x in d.items():
        y = d.get((j, i), 0.0)
        if y: r.append(i); c.append(j); v.append(math.sqrt(x * y))
    return sps.csr_matrix((v, (r, c)), shape=B.shape)


def orbit_ground(order, Ss, Sh, t, K=1.0):
    H = -(K * Ss + t * Sh)
    if H.shape[0] < 3000: ev, V = np.linalg.eigh(H.toarray()); e0, psi = ev[0], V[:, 0]
    else: ev, V = eigsh(H, k=1, which="SA", tol=1e-12, maxiter=500000); e0, psi = ev[0], V[:, 0]
    p = psi**2; sq = np.array([all(len(b) == 4 for b in st) for st in order])
    sq2 = np.array([all(len(b) == 4 and sum(b) == 2 for b in st) for st in order])
    conn = np.array([len(st) == 1 for st in order])
    return dict(E0=float(e0), P_squares=float(p[sq].sum()), P_squares_2each=float(p[sq2].sum()), P_connected=float(p[conn].sum()))


# ---------- full labeled model (copied from E239, no import side effects)
def cycle_type(N, E):
    adj = defaultdict(list)
    for a, b in E: adj[a].append(b); adj[b].append(a)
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
                res.append([e for k, e in enumerate(E) if k not in (i, j)] + [e1, e2])
    return res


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


def full_model(N, m, stats):
    G = labeled_2reg(N); gi = {g: i for i, g in enumerate(G)}; ng = len(G)
    Ar, Ac = [], []
    for g in G:
        for nE in switches(N, list(g)): Ar.append(gi[g]); Ac.append(gi[tuple(sorted(nE))])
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
    blocks = [hop(g) for g in G]; types = [cycle_type(N, list(g)) for g in G]
    occ_arr = np.array([[1 if q in o else 0 for q in range(N)] for o in occs])
    return G, Asw, blocks, types, occs, occ_arr


def full_ground(model, t, K=1.0):
    G, Asw, blocks, types, occs, occ_arr = model; ng, no = len(G), len(occs)
    H = sps.csr_matrix(-K * sps.kron(Asw, sps.identity(no)) - t * sps.block_diag(blocks))
    ev, V = eigsh(H, k=1, which="SA", tol=1e-12, maxiter=500000); psi = (V[:, 0]**2).reshape(ng, no)
    wg = psi.sum(1); sq = np.array([ty == (4, 4) for ty in types]); conn = np.array([ty == (8,) for ty in types])
    # squares with two per square
    sq2 = 0.0
    for gidx in np.nonzero(sq)[0]:
        g = G[gidx]; adj = defaultdict(set)
        for a, b in g: adj[a].add(b); adj[b].add(a)
        comp0 = set(); st = [0]
        while st:
            u = st.pop()
            if u in comp0: continue
            comp0.add(u); st += list(adj[u])
        mask = occ_arr[:, sorted(comp0)].sum(1) == 2; sq2 += psi[gidx, mask].sum()
    return dict(E0=float(ev[0]), P_squares=float(wg[sq].sum()), P_squares_2each=float(sq2), P_connected=float(wg[conn].sum()))


if __name__ == "__main__":
    out = dict(experiment="E245"); v = {}
    T0 = time.time()
    orb = {}
    for N in (8, 12, 16):
        t1 = time.time(); order, Ss, Sh = orbit_model(N, N // 2); orb[N] = (order, Ss, Sh)
        print("orbits", N, len(order), round(time.time() - t1, 1), flush=True)
    grid = [0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000, 3000]
    scan = {N: [dict(t=t, **orbit_ground(*orb[N], t)) for t in grid] for N in orb}
    for N in scan: print(N, [(r["t"], round(r["P_squares"], 4), round(r["P_connected"], 4)) for r in scan[N]], flush=True)
    # E245a full check N = 8
    fm = full_model(8, 4, "boson"); chk = []
    for t in (1.0, 10.0):
        a = full_ground(fm, t); b = orbit_ground(*orb[8], t); chk.append(dict(t=t, full=a, orbit=b))
    v["E245a"] = bool(all(abs(c["full"]["E0"] - c["orbit"]["E0"]) < 1e-8 and abs(c["full"]["P_squares"] - c["orbit"]["P_squares"]) < 1e-8
                          for c in chk))
    print("E245a", chk, flush=True)
    p100 = {N: [r for r in scan[N] if r["t"] == 100][0]["P_squares"] for N in scan}
    v["E245b"] = bool(p100[8] > 0.9 and p100[12] > 0.9)
    v["E245b_N16"] = bool(p100[16] > 0.9)
    tstar = {}
    for N in scan:
        f = lambda lt: orbit_ground(*orb[N], 10**lt)["P_squares"] - 0.5
        try: tstar[N] = 10**brentq(f, -1, 4, xtol=1e-4)
        except ValueError: tstar[N] = None
    v["E245c"] = bool(tstar[8] and tstar[12] and tstar[12] / tstar[8] > 1.5)
    print("tstar", tstar, flush=True)
    # E245d fermions
    ff = full_model(8, 4, "fermion"); ferm = [dict(t=t, **full_ground(ff, t)) for t in (1.0, 10.0, 100.0)]
    print("fermions", ferm, flush=True)
    out.update(scan={str(N): s for N, s in scan.items()}, n_orbits={str(N): len(orb[N][0]) for N in orb}, E245a=chk,
               tstar={str(N): x for N, x in tstar.items()}, fermion_N8=ferm,
               scaling_note="switch row total N(N-4)+3m3+2m4 grows ~N^2 (graph kinetic energy) while the half-filling matter "
                            "advantage N(1/sqrt2 - 2/pi) grows ~0.0705 N", runtime_s=time.time() - T0)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E245_finite_coupling_half_filling.json"), "w"), indent=1, default=float)
