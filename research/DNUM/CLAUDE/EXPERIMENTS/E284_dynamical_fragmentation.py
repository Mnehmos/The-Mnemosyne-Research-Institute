"""
CLAUDE-DNUM E284 — quantum and classical dynamical fragmentation of regular graphs (CP39; registered in
CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run).
 quantum: exact S_N-symmetric-sector dynamics of H = −(K0/N) A_sw on all unlabeled classes reachable by 2-switches from the start
          graph (cubic prisms C_m x K2, N = 8..14; 4-regular tori 3x3, 3x4). <λ'|A|λ> = sqrt(n(λ→λ') n(λ'→λ)); detailed balance
          n(λ→λ')|O_λ| = n(λ'→λ)|O_λ'|, |O| = N!/|Aut| checked for every pair (also checks the Aut computation).
          E284a short-time slope of P_disc = 2 k_BFS (1 %). E284b diagonal ensemble vs microcanonical; return probability percentile.
 markov:  E284c classical uniform switching on L x L tori, L = 8, 16, 32, 4 seeds, 20 N accepted switches.
Output: DATA/E284_dynamical_fragmentation.json (quantum), DATA/E284_markov.json
"""
import json, os, math, sys, time
from collections import deque, defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graph_tools_cp39 import canon, comps, switch_children, torus, prism, e
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def enumerate_classes(n, E0):
    c0 = canon(n, E0); reps = {c0: frozenset(E0)}; order = [c0]; q = deque([c0]); child = {}
    while q:
        c = q.popleft(); cnt = defaultdict(int)
        for ch in switch_children(reps[c]):
            cc = canon(n, ch); cnt[cc] += 1
            if cc not in reps: reps[cc] = ch; order.append(cc); q.append(cc)
        child[c] = cnt
    return order, reps, child


def quantum(name, n, E0, K0=1.0):
    t0 = time.time(); order, reps, child = enumerate_classes(n, E0); ix = {c: i for i, c in enumerate(order)}; M = len(order)
    aut = np.array([canon(n, reps[c], with_aut=True)[1] for c in order], float)
    logO = math.lgamma(n + 1) - np.log(aut)
    Nmat = np.zeros((M, M))
    for c in order:
        for cc, k in child[c].items(): Nmat[ix[cc], ix[c]] = k       # n(c→cc) stored at [cc, c]
    db = 0.0
    for i in range(M):
        for j in np.nonzero(Nmat[:, i])[0]:
            lhs = math.log(Nmat[j, i]) + logO[i]; rhs = math.log(Nmat[i, j]) + logO[j] if Nmat[i, j] > 0 else -1e300
            db = max(db, abs(lhs - rhs))
    H = -(K0 / n) * np.sqrt(Nmat * Nmat.T)
    disc = np.array([len(c) > 1 for c in order], float)
    # BFS distance in class graph to nearest disconnected
    dist = {order[0]: 0}; q = deque([order[0]]); kbfs = None
    while q:
        c = q.popleft()
        if len(c) > 1: kbfs = dist[c]; break
        for cc in child[c]:
            if cc not in dist: dist[cc] = dist[c] + 1; q.append(cc)
    w, V = np.linalg.eigh(H); c0 = V[0, :]
    def ev(t):
        return V @ (np.exp(-1j * w * t) * c0)
    def ev_taylor(t):                                     # direct series: no cancellation for the small disconnected amplitudes
        psi = np.zeros(M, complex); psi[0] = 1; term = psi.copy(); tot = psi.copy()
        for j in range(1, 60):
            term = (-1j * t / j) * (H @ term); tot += term
        return tot
    ts = np.logspace(-3, -2, 6); Pd = np.array([float(np.sum(np.abs(ev_taylor(t))**2 * disc)) for t in ts])
    slope = float(np.polyfit(np.log(ts), np.log(Pd), 1)[0]) if np.all(Pd > 0) else None
    # diagonal ensemble with exact handling of degenerate blocks
    groups = []; i = 0
    while i < M:
        j = i
        while j + 1 < M and abs(w[j + 1] - w[i]) < 1e-10: j += 1
        groups.append((i, j + 1)); i = j + 1
    def diag_avg(obs_diag, psi0):
        tot = 0.0
        for a, b in groups:
            Vb = V[:, a:b]; amp = Vb.T @ psi0; proj = Vb @ amp
            tot += float(np.sum(obs_diag * proj**2))
        return tot
    psi0 = np.zeros(M); psi0[0] = 1
    Pbar_disc = diag_avg(disc, psi0)
    Ebar = float(H[0, 0]); dE = float(math.sqrt(max((H @ psi0) @ (H @ psi0) - Ebar**2, 0)))
    win = np.abs(w - Ebar) <= dE; Pn = (V**2).T @ disc
    P_mc = float(Pn[win].mean()) if win.any() else None
    # return probability for every start class (diagonal ensemble, degenerate-safe)
    ret = np.zeros(M)
    for a, b in groups:
        Vb = V[:, a:b]; G = Vb @ Vb.T                      # projector
        ret += np.diag(G)**2                               # time-averaged return prob = Σ_blocks (P_b)_ii², degenerate-safe
    P0 = float(ret[0]); pct = float(np.mean(ret < P0) * 100)
    tl = np.linspace(0, 400, 401); traj = [float(np.sum(np.abs(ev(t))**2 * disc)) for t in tl[::10]]
    out = dict(name=name, N=n, classes=M, n_disconnected_classes=int(disc.sum()), detailed_balance_max_logdev=db, k_bfs=kbfs,
               short_slope=slope, short_pred=2 * kbfs if kbfs is not None else None,
               E284a=bool(slope is not None and kbfs is not None and abs(slope - 2 * kbfs) / (2 * kbfs) < 0.01),
               Pbar_disc=Pbar_disc, P_mc=P_mc, mc_window_states=int(win.sum()), P0=P0, P0_percentile=pct,
               P0_median=float(np.median(ret)), P0_p90=float(np.percentile(ret, 90)),
               protection=bool(P_mc is not None and Pbar_disc < 0.5 * P_mc and pct >= 90),
               orbit_weighted_disc=float(np.sum(np.exp(logO - logO.max()) * disc) / np.sum(np.exp(logO - logO.max()))),
               P_disc_traj_t=tl[::10].tolist(), P_disc_traj=traj, degenerate_blocks=sum(1 for a, b in groups if b - a > 1),
               wall_s=time.time() - t0)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list)}), flush=True)
    return out


def bfs_dist(adj, s):
    d = {s: 0}; q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d


def markov(args):
    L, seed = args; rng = np.random.default_rng(28400 + 100 * L + seed); n, E = torus((L, L)); E = list(E); S = set(E)
    pos = [(i // L, i % L) for i in range(n)]
    def tdist(a, b):
        dx = abs(pos[a][0] - pos[b][0]); dy = abs(pos[a][1] - pos[b][1]); return min(dx, L - dx) + min(dy, L - dy)
    target = 20 * n; samples = sorted(set([0] + [int(x) for x in np.unique(np.round(np.logspace(0, math.log10(target), 30)))]))
    rows = []; acc = 0; ln = math.log(n); thr = 2 * ln / math.log(3); t_thr = None
    def measure():
        adj = [[] for _ in range(n)]
        for a, b in E: adj[a].append(b); adj[b].append(a)
        cs = comps(n, E); lf = max(len(c) for c in cs) / n
        srcs = rng.choice(n, 16, replace=False); diam = 0; md = []
        for s in srcs:
            d = bfs_dist(adj, int(s)); diam = max(diam, max(d.values())); md.append(np.mean(list(d.values())))
        far = float(np.mean([tdist(a, b) > 1 for a, b in E]))
        return dict(acc=acc, comps=len(cs), largest=lf, diam=int(diam), mean_d=float(np.mean(md)), shortcut_frac=far)
    si = 0
    while acc <= target:
        if si < len(samples) and acc == samples[si]:
            r = measure(); rows.append(r); si += 1
            if t_thr is None and r["mean_d"] < thr: t_thr = acc
        i, j = rng.integers(len(E), size=2)
        if i == j: continue
        a, b = E[i]; c, d = E[j]
        if len({a, b, c, d}) < 4: continue
        if rng.random() < 0.5: c, d = d, c
        n1, n2 = e(a, c), e(b, d)
        if n1 in S or n2 in S: continue
        S -= {E[i], E[j]}; S |= {n1, n2}; E[i] = n1; E[j] = n2; acc += 1
    return dict(L=L, seed=seed, rows=rows, accepted_at_threshold=t_thr, threshold_mean_d=thr,
                connected_all=bool(all(r["largest"] >= 0.99 for r in rows)), reached_by_2N=bool(t_thr is not None and t_thr <= 2 * n))


if __name__ == "__main__":
    part = sys.argv[1]; t0 = time.time()
    if part == "quantum":
        res = []
        for m in (4, 5, 6, 7):
            n, E = prism(m); res.append(quantum(f"prism{m}", n, E))
        for dims in ((3, 3), (3, 4)):
            n, E = torus(dims); res.append(quantum(f"torus{dims[0]}x{dims[1]}", n, E))
        out = dict(experiment="E284 quantum", runs=res, E284a=all(r["E284a"] for r in res),
                   E284b_protection_any=any(r["protection"] for r in res), wall_s=time.time() - t0)
        json.dump(out, open(os.path.join(ROOT, "DATA", "E284_dynamical_fragmentation.json"), "w"), indent=1)
    else:
        from multiprocessing import Pool
        jobs = [(L, s) for L in (32, 16, 8) for s in range(4)]
        with Pool(3) as p: res = p.map(markov, jobs)
        out = dict(experiment="E284c markov", runs=res, connected_runs=sum(r["connected_all"] for r in res),
                   locality_lost_by_2N=sum(r["reached_by_2N"] for r in res), n_runs=len(res), wall_s=time.time() - t0)
        out["E284c"] = bool(out["connected_runs"] >= 11 and out["locality_lost_by_2N"] == len(res))
        json.dump(out, open(os.path.join(ROOT, "DATA", "E284_markov.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "runs"}), flush=True)
