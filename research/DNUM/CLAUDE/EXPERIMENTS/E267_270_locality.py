"""
CLAUDE-DNUM E267–E270 — interaction range, collective local topology change, formation vs persistence, operational propagation
(CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012, before this run).
Geometry = labeled 2-regular graphs, 2-switches (E263 implementation). Switch locality measures:
  intrinsic edge distance d_G(e1,e2) = min graph distance between endpoints of the two removed edges (inf across components);
  for the reverse move the removed edges are the added ones, so a Hermitian rule must depend symmetrically on (d_G, d_G').
  Rmax(r): allowed iff max(d_G, d_G') <= r     Rmin(r): allowed iff min(d_G, d_G') <= r     X(xi): amplitude exp(-max/xi)
  Bg(r):  allowed iff the four vertices lie in a circular label window of span <= r (fixed background ring; symmetric by construction)
Output: DATA/E267_270_locality.json (E268 BFS) and DATA/E267_270_locality_<part>.json for parts e267, e269, e270 (run separately)
"""
import json, os, math, sys, time
from collections import Counter, deque, defaultdict
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
sys.path.insert(0, os.path.dirname(__file__))
from E263_265_switch_combinatorics import ring, e, components
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
INF = 10**6


def cycles_of(E, N):
    adj = defaultdict(list)
    for a, b in E: adj[a].append(b); adj[b].append(a)
    seen = [False] * N; comp = [0] * N; pos = [0] * N; length = []
    for s in range(N):
        if seen[s]: continue
        cid = len(length); prev = None; u = s; k = 0
        while True:
            seen[u] = True; comp[u] = cid; pos[u] = k; k += 1
            nx = adj[u][0] if adj[u][0] != prev else adj[u][1]
            prev, u = u, nx
            if u == s: break
        length.append(k)
    return comp, pos, length


def vdist(cp, a, b):
    comp, pos, length = cp
    if comp[a] != comp[b]: return INF
    d = abs(pos[a] - pos[b]); return min(d, length[comp[a]] - d)


def edist(cp, e1, e2): return min(vdist(cp, p, q) for p in e1 for q in e2)


def span_ok(vs, N, r):
    s = sorted(vs)
    gaps = [s[(i + 1) % 4] - s[i] + (N if i == 3 else 0) for i in range(4)]
    return N - max(gaps) <= r


def switches_meta(E, N):
    El = sorted(E); cp = cycles_of(E, N)
    for i in range(len(El)):
        a, b = El[i]
        for j in range(i + 1, len(El)):
            c, d = El[j]
            if len({a, b, c, d}) < 4: continue
            dG = edist(cp, (a, b), (c, d))
            for n1, n2 in ((e(a, c), e(b, d)), (e(a, d), e(b, c))):
                if n1 in E or n2 in E: continue
                H = (E - {El[i], El[j]}) | {n1, n2}
                yield H, dG, n1, n2, (a, b, c, d)


def amp(rule, dG, dH, verts, N):
    kind, par = rule
    if kind == "U": return 1.0
    if kind == "Rmax": return 1.0 if max(dG, dH) <= par else 0.0
    if kind == "Rmin": return 1.0 if min(dG, dH) <= par else 0.0
    if kind == "X": m = max(dG, dH); return 0.0 if m >= INF else math.exp(-m / par)
    if kind == "Bg": return 1.0 if span_ok(verts, N, par) else 0.0
    raise ValueError(kind)


RULES = [("U", 0), ("Rmax", 2), ("Rmin", 2), ("X", 1.0), ("Bg", 3)]


def e267_quantum(N=9, tmax=20.0, nt=81):
    G0 = ring(N); idx = {G0: 0}; order = [G0]; trans = []; q = 0
    while q < len(order):
        G = order[q]
        for H, dG, n1, n2, verts in switches_meta(G, N):
            j = idx.get(H)
            if j is None: j = len(order); idx[H] = j; order.append(H)
            if j > q or True: trans.append((q, j, dG, n1, n2, verts))
        q += 1
    n = len(order); cpH = {}
    comps = [components(G, N) for G in order]
    conn = np.array([len(c) == 1 for c in comps]); largest = np.array([max(c) / N for c in comps]); micro = np.array([min(c) <= 4 for c in comps])
    ncomp = np.array([len(c) for c in comps])
    res = {}
    # distance of the added edges in the target graph (reverse move removes them)
    cps = [None] * n
    def cpj(j):
        if cps[j] is None: cps[j] = cycles_of(order[j], N)
        return cps[j]
    dH = [edist(cpj(j), n1, n2) for (i, j, dG, n1, n2, verts) in trans]
    merge_nonlocal = sum(1 for k, (i, j, dG, *_ ) in enumerate(trans) if ncomp[j] < ncomp[i] and dG >= INF)
    merges = sum(1 for (i, j, *_ ) in trans if ncomp[j] < ncomp[i])
    for rule in RULES:
        vals = np.array([amp(rule, tr[2], dH[k], tr[5], N) for k, tr in enumerate(trans)])
        rows = [tr[1] for tr in trans]; cols = [tr[0] for tr in trans]
        A = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        herm = float(abs(A - A.T).max())
        deg0 = float(np.sum(A[:, 0].toarray()**2)); degU = float(N * (N - 4))   # = deg of C_N under U (E264c), so U has scale 1
        scale = math.sqrt(degU / deg0) if deg0 > 0 else 0.0
        H = -(1.0 / N) * scale * A.astype(complex)
        psi0 = np.zeros(n, complex); psi0[0] = 1
        tr_ = expm_multiply(-1j * H, psi0, start=0, stop=tmax, num=nt, endpoint=True); P = np.abs(tr_)**2
        changes_ncomp = bool(np.max(P[:, ncomp != 1].sum(axis=1)) > 1e-12)
        # which transitions are allowed AND change the component number
        topo = sum(1 for k, tr in enumerate(trans) if vals[k] != 0 and ncomp[tr[1]] != ncomp[tr[0]])
        res[f"{rule[0]}{rule[1]}"] = dict(hermiticity_err=herm, scale=scale, deg_ring=deg0, topology_changing_allowed=topo,
                                         component_number_changes=changes_ncomp,
                                         t=np.linspace(0, tmax, nt)[::4].tolist(), P_conn=P[::4] @ conn.astype(float) if False else (P @ conn)[::4].tolist(),
                                         largest=(P @ largest)[::4].tolist(), micro=(P @ micro)[::4].tolist())
        print("E267q", rule, herm, deg0, topo, changes_ncomp, flush=True)
    return dict(N=N, dim=n, transitions=len(trans), merges=merges, merges_at_infinite_distance=merge_nonlocal, rules=res)


# ---------------- classical symmetric-rate Markov at large N ----------------
def classical(N, rule, sweeps, rng, nrec=20):
    E = set(ring(N)); rec = []; per = sweeps * N // nrec; acc = 0
    for step in range(sweeps * N):
        El = list(E)
        e1 = El[int(rng.integers(len(El)))]; e2 = El[int(rng.integers(len(El)))]
        a, b = e1; c, d = e2
        if len({a, b, c, d}) == 4:
            n1, n2 = (e(a, c), e(b, d)) if rng.random() < 0.5 else (e(a, d), e(b, c))
            if n1 not in E and n2 not in E:
                if rule[0] == "U": p = 1.0
                elif rule[0] == "Bg": p = 1.0 if span_ok((a, b, c, d), N, rule[1]) else 0.0
                else:
                    cpG = cycles_of(E, N); dG = edist(cpG, e1, e2)
                    if rule[0] in ("Rmax", "X") and dG >= INF: p = 0.0
                    else:
                        H = (E - {e1, e2}) | {n1, n2}; dH = edist(cycles_of(H, N), n1, n2); p = amp(rule, dG, dH, (a, b, c, d), N)
                if p > 0 and rng.random() < p:
                    E -= {e1, e2}; E |= {n1, n2}; acc += 1
        if (step + 1) % per == 0:
            c = components(E, N); rec.append((len(c) == 1, max(c) / N, min(c) <= 4, len(c)))
    return rec, acc


def e267_classical():
    out = {}
    for N in (64, 256):
        for rule in RULES:
            rng = np.random.default_rng(267 + N); runs = 10 if N == 64 else 4
            sweeps = 20 if N == 64 else 6
            R = [classical(N, rule, sweeps, rng) for _ in range(runs)]
            recs = np.array([[list(map(float, x)) for x in r[0]] for r in R])
            out[f"{N}|{rule[0]}{rule[1]}"] = dict(P_conn=recs[:, :, 0].mean(0).tolist(), largest=recs[:, :, 1].mean(0).tolist(),
                                                  micro=recs[:, :, 2].mean(0).tolist(), ncomp=recs[:, :, 3].mean(0).tolist(),
                                                  accepted_per_vertex=float(np.mean([r[1] for r in R]) / N), sweeps=sweeps, runs=runs)
            print("E267c", N, rule, out[f"{N}|{rule[0]}{rule[1]}"]["P_conn"][-1], out[f"{N}|{rule[0]}{rule[1]}"]["largest"][-1], flush=True)
    return out


# ---------------- E268: minimum order of background-local macroscopic separation ----------------
def bg_moves(E, N, r):
    for i in range(N):
        win = set((i + k) % N for k in range(r + 1))
        El = sorted(x for x in E if x[0] in win and x[1] in win)
        for p in range(len(El)):
            a, b = El[p]
            for q in range(p + 1, len(El)):
                c, d = El[q]
                if len({a, b, c, d}) < 4: continue
                for n1, n2 in ((e(a, c), e(b, d)), (e(a, d), e(b, c))):
                    if n1 in E or n2 in E: continue
                    yield (E - {El[p], El[q]}) | {n1, n2}


def pen(E, N):
    c = components(E, N); return 3 * sum(1 for x in c if x == 3) + 2 * sum(1 for x in c if x == 4)


def e268_bfs(N, r, Lmin, cap=3_000_000):
    G0 = ring(N); dist = {G0: 0}; bar = {G0: 0}; dq = deque([G0]); found = None; best_bar = None
    while dq:
        G = dq.popleft(); dG = dist[G]
        if found is not None and dG >= found: break
        for H in bg_moves(G, N, r):
            b = max(bar[G], pen(H, N))
            if H not in dist:
                dist[H] = dG + 1; bar[H] = b; dq.append(H)
                c = components(H, N)
                if len(c) >= 2 and min(c) >= Lmin:
                    if found is None or dG + 1 < found: found = dG + 1; best_bar = b
                    elif dG + 1 == found: best_bar = min(best_bar, b)
            elif dist[H] == dG + 1 and b < bar[H]:
                bar[H] = b
        if len(dist) > cap: return dict(N=N, r=r, Lmin=Lmin, k_star=None, capped=True, states=len(dist))
    return dict(N=N, r=r, Lmin=Lmin, k_star=found, barrier_min_over_shortest=best_bar, states=len(dist), capped=False,
                lower_bound=max(1, math.ceil((2 * Lmin - 2) / (2 * r - 2))))


def zigzag_target(N):
    """two zigzag cycles on the label arcs [0, N/2) and [N/2, N): edges of label length <= 2 (background-local for r >= 2)"""
    E = set()
    for lo in (0, N // 2):
        k = N // 2 if lo == 0 else N - N // 2; arc = list(range(lo, lo + k))
        seq = arc[0::2] + arc[1::2][::-1]
        for i in range(len(seq)): E.add(e(seq[i], seq[(i + 1) % len(seq)]))
    return frozenset(E)


def crossing_sum(E, N):
    tot = 0
    for a, b in E:
        d = abs(a - b); tot += min(d, N - d)
    return tot


# ---------------- E269: formation vs persistence (kinetic MC, Bg(3), E = w(3 n3 + 2 n4)) ----------------
class Cyc:
    """2-regular graph with incremental component bookkeeping by full recomputation on accepted moves only"""
    def __init__(self, N):
        self.N = N; self.E = set(ring(N)); self.c = components(self.E, N)


def _step_block(st, T, nprop, N, r, w, rng, stats=None):
    E, comp = st
    for _ in range(nprop):
        i = int(rng.integers(N)); win = [(i + k) % N for k in range(r + 1)]; ws = set(win)
        # pick two edges inside the background window: two random window vertices and one incident edge each
        a = win[int(rng.integers(r + 1))]; c = win[int(rng.integers(r + 1))]
        nb = adjmap(E)
        b = nb[a][int(rng.integers(2))]; d = nb[c][int(rng.integers(2))]
        if len({a, b, c, d}) < 4 or b not in ws or d not in ws: continue
        n1, n2 = (e(a, c), e(b, d)) if rng.random() < 0.5 else (e(a, d), e(b, c))
        if n1 in E or n2 in E: continue
        E2 = (E - {e(a, b), e(c, d)}) | {n1, n2}; c2 = components(E2, N)
        dE = w * ((3 * c2.count(3) + 2 * c2.count(4)) - (3 * comp.count(3) + 2 * comp.count(4)))
        if dE <= 0 or rng.random() < math.exp(-dE / T):
            if stats is not None:
                macro0 = sorted(x for x in comp if x >= N // 8); macro1 = sorted(x for x in c2 if x >= N // 8)
                if macro0 != macro1: stats["macro_events"] += 1
            E, comp = E2, c2
    return E, comp


def _e269_ramp(args):
    """One cooling ramp: T from 3 to 0.1 geometrically over tauQ sweeps (1 sweep = N proposals), 40 blocks."""
    N, r, w, tauQ, seed = args
    rng = np.random.default_rng(seed)
    st = (set(ring(N)), components(ring(N), N)); st = _step_block(st, 3.0, 20 * N, N, r, w, rng)
    nblk = 40
    for k in range(nblk):
        T = 3.0 * (0.1 / 3.0)**((k + 1) / nblk); st = _step_block(st, T, tauQ * N // nblk, N, r, w, rng)
    comp = st[1]
    return dict(n_macro=sum(1 for x in comp if x >= N // 8), ncomp=len(comp), largest=max(comp) / N, micro=sum(1 for x in comp if x <= 4))


def e269(N=128, r=3, w=1.0, rng=None):
    # Registered design (CP38 pre-registration): tau_Q in {1e2, 1e3, 1e4} sweeps, 40 runs each.
    # (An earlier unrun draft of this function used 8 runs and tau_Q = 10/30/100 x 4 proposals per vertex;
    #  it was replaced before E269 was executed.)
    rng = rng or np.random.default_rng(269)
    out = {}
    rates = []
    for T in (3.0, 1.5, 1.0, 0.7, 0.5, 0.35):
        st = (set(ring(N)), components(ring(N), N)); st = _step_block(st, T, 20 * N, N, r, w, rng)       # burn-in
        stats = {"macro_events": 0}; nprop = 60 * N; st = _step_block(st, T, nprop, N, r, w, rng, stats)
        rates.append(dict(T=T, macro_events_per_proposal=stats["macro_events"] / nprop, ncomp=len(st[1]),
                          n_macro=sum(1 for x in st[1] if x >= N // 8), largest=max(st[1]) / N, micro=sum(1 for x in st[1] if x <= 4)))
        print("E269 T", rates[-1], flush=True)
    out["fixed_T"] = rates
    good = [x for x in rates if x["macro_events_per_proposal"] > 0 and 0.3 <= x["T"] <= 1.0]
    if len(good) >= 3:
        B = -np.polyfit([1 / x["T"] for x in good], [math.log(x["macro_events_per_proposal"]) for x in good], 1)[0]
        out["arrhenius_B"] = float(B)
    else:
        out["arrhenius_B"] = None
    out["arrhenius_points_used"] = len(good)
    from multiprocessing import Pool
    ramps = []
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        for tauQ in (100, 1000, 10000):
            t1 = time.time()
            res = p.map(_e269_ramp, [(N, r, w, tauQ, 269000 + 1000 * int(math.log10(tauQ)) + run) for run in range(40)])
            nm = [x["n_macro"] for x in res]
            ramps.append(dict(tauQ_sweeps=tauQ, runs=len(res), n_macro_frozen=float(np.mean(nm)),
                              n_macro_se=float(np.std(nm, ddof=1) / math.sqrt(len(nm))), dist=nm,
                              ncomp_mean=float(np.mean([x["ncomp"] for x in res])),
                              largest_mean=float(np.mean([x["largest"] for x in res])),
                              micro_mean=float(np.mean([x["micro"] for x in res])), sec=time.time() - t1))
            print("E269 ramp", ramps[-1], flush=True)
    out["ramps"] = ramps
    return out


def _e269p_chain(args):
    """POST-HOC (written after the registered E269 fixed-T chains gave < 3 temperatures with events).
    Long fixed-T chain from the ring; counts (i) changes of the macro-component size list (registered observable)
    and (ii) changes of the NUMBER of macro components (>= N/8), i.e. genuine macroscopic separations/mergers."""
    N, r, w, T, nprop, seed = args
    rng = np.random.default_rng(seed)
    st = (set(ring(N)), components(ring(N), N)); st = _step_block(st, T, 20 * N, N, r, w, rng)
    ev_list = 0; ev_num = 0; blk = N
    E, comp = st
    for _ in range(nprop // blk):
        m0 = sorted(x for x in comp if x >= N // 8)
        E, comp = _step_block((E, comp), T, blk, N, r, w, rng)
        m1 = sorted(x for x in comp if x >= N // 8)
        if m0 != m1: ev_list += 1
        if len(m0) != len(m1): ev_num += 1
    return dict(T=T, sweeps=nprop // N, list_change_sweeps=ev_list, number_change_sweeps=ev_num, final_ncomp=len(comp),
                final_nmacro=sum(1 for x in comp if x >= N // 8))


def e269_posthoc(N=128, r=3, w=1.0):
    from multiprocessing import Pool
    Ts = (1.5, 1.2, 1.0, 0.85, 0.7, 0.6, 0.5)
    jobs = [(N, r, w, T, 2000 * N, 26900 + 100 * i + c) for i, T in enumerate(Ts) for c in range(8)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        res = p.map(_e269p_chain, jobs)
    rows = []
    for T in Ts:
        rr = [x for x in res if x["T"] == T]; sw = sum(x["sweeps"] for x in rr)
        rows.append(dict(T=T, chains=len(rr), sweeps=sw, list_rate=sum(x["list_change_sweeps"] for x in rr) / sw,
                         number_rate=sum(x["number_change_sweeps"] for x in rr) / sw,
                         final_nmacro=[x["final_nmacro"] for x in rr]))
        print("E269p", rows[-1], flush=True)
    out = dict(rows=rows, note="POST-HOC; rates per sweep (N proposals); window 0.3 <= T <= 1.0 for fits")
    for key in ("list_rate", "number_rate"):
        g = [x for x in rows if x[key] > 0 and 0.3 <= x["T"] <= 1.0]
        out["B_" + key] = (float(-np.polyfit([1 / x["T"] for x in g], [math.log(x[key]) for x in g], 1)[0]) if len(g) >= 3 else None)
        out["points_" + key] = len(g)
    return out


def adjmap(E):
    nb = defaultdict(list)
    for a, b in E: nb[a].append(b); nb[b].append(a)
    return nb


# ---------------- E270: one particle on an evolving geometry ----------------
def e270(N, K0s=(0.0, 0.25, 1.0, 4.0)):
    G0 = ring(N); idx = {G0: 0}; order = [G0]; rows = []; cols = []; q = 0
    from E263_265_switch_combinatorics import switches
    while q < len(order):
        for H in switches(order[q]):
            j = idx.get(H)
            if j is None: j = len(order); idx[H] = j; order.append(H)
            rows.append(j); cols.append(q)
        q += 1
    n = len(order); Ag = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    # hopping block-diagonal: H_hop(G) = -A(G) on positions
    hr, hc = [], []
    for g, E in enumerate(order):
        for a, b in E: hr += [g * N + a, g * N + b]; hc += [g * N + b, g * N + a]
    Hhop = sp.csr_matrix((-np.ones(len(hr)), (hr, hc)), shape=(n * N, n * N))
    Igeo = sp.kron(Ag, sp.identity(N), format="csr")
    anti = N // 2; out = {}
    psi0 = np.zeros(n * N, complex); psi0[0 * N + 0] = 1
    tg = np.concatenate([np.logspace(-3, -1, 9), np.linspace(0.2, 6, 30)])
    for K0 in K0s:
        H = (-(K0 / N) * Igeo + Hhop).astype(complex)
        P = []
        prev_t = 0.0; psi = psi0.copy()
        for t in tg:
            psi = expm_multiply(-1j * H * (t - prev_t), psi); prev_t = t
            pa = float(np.sum(np.abs(psi.reshape(n, N)[:, anti])**2)); P.append(pa)
        P = np.array(P)
        small = tg <= 1e-2 + 1e-12
        slope = float(np.polyfit(np.log(tg[small]), np.log(np.maximum(P[small], 1e-300)), 1)[0])
        arr = float(tg[np.argmax(P >= 1e-3)]) if np.any(P >= 1e-3) else None
        out[str(K0)] = dict(t=tg.tolist(), P_antipode=P.tolist(), loglog_slope_small_t=slope, arrival_1e3=arr)
        print("E270", N, K0, slope, arr, flush=True)
    i05 = int(np.argmin(np.abs(tg - 0.5)))
    ratio = out["1.0"]["P_antipode"][i05] / max(out["0.0"]["P_antipode"][i05], 1e-300)
    return dict(N=N, dim=n * N, by_K0=out, ratio_t05_K1_vs_frozen=ratio, t05=float(tg[i05]))


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E267-E270"); part = sys.argv[1] if len(sys.argv) > 1 else "all"
    path = os.path.join(ROOT, "DATA", "E267_270_locality.json" if part in ("all", "e268") else f"E267_270_locality_{part}.json")
    if os.path.exists(path): out = json.load(open(path))
    if part in ("all", "e267"):
        out["E267_quantum"] = q = e267_quantum()
        cons = {k: not v["component_number_changes"] for k, v in q["rules"].items()}
        out["E267a"] = bool(cons["Rmax2"] and cons["X1.0"] and not cons["U0"] and not cons["Rmin2"])
        out["E267c"] = dict(merges=q["merges"], merges_at_infinite_distance=q["merges_at_infinite_distance"])
        out["E267_classical"] = e267_classical()
    if part in ("all", "e268"):
        bfs = []
        # scope (set after run 1, which was stopped at N = 32 after ~1 h; its log is DATA/E268_run1_partial_killed.log):
        # r = 3 up to N = 24, r = 4 up to N = 20
        for r in (3, 4):
            for N in range(6, 25 if r == 3 else 21):
                for Lmin in sorted({3, max(3, math.ceil(N / 4))}):
                    t1 = time.time(); x = e268_bfs(N, r, Lmin); x["sec"] = time.time() - t1; bfs.append(x); print("E268", x, flush=True)
        out["E268_bfs"] = bfs
        cons = []
        for N in (16, 32, 64, 128, 256):
            Z = zigzag_target(N); c = components(Z, N)
            cons.append(dict(N=N, target_components=c, crossing_sum_ring=N, crossing_sum_target=crossing_sum(Z, N),
                             general_lower_bound_r3_Lmin_N4=math.ceil((2 * math.ceil(N / 4) - 2) / 4)))
        out["E268_crossing"] = cons
        ks = [x for x in bfs if x["k_star"] is not None]
        out["E268b"] = bool(all(x["k_star"] >= x["lower_bound"] for x in ks))
    if part == "e269p":
        out["E269_posthoc"] = e269_posthoc()
    if part in ("all", "e269"):
        out["E269"] = e269()
    if part in ("all", "e270"):
        out["E270"] = {str(N): e270(N) for N in (8, 9)}
        out["E270a"] = bool(all(v["ratio_t05_K1_vs_frozen"] > 10 for v in out["E270"].values()))
    out["wall_s_" + part] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
