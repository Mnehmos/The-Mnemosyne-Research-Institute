"""
CLAUDE-DNUM E294 — intrinsic distance-dependent rearrangement with microscopic reversibility (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run).
 exact:  labelled 2-regular N = 8 (3,507 graphs) and cubic N = 8 (19,355): naive kernel k_n = e^{−ℓ_f/ξ} vs symmetric
         k_s = e^{−(ℓ_f+ℓ_r)/2ξ}; detailed balance, stationary laws, KL from Boltzmann, P(connected), irreducibility, spectral gap.
         Distances between components: uncapped (∞, rate 0) and capped at D = N, both reported.
 torus:  32×32, β = 0, uniform vs k_s ξ ∈ {0.5, 1, 2}, 3 seeds, 20 N proposals, BFS cap 16; long run ξ = 1 to 200 N (1 seed).
 continuum: spectral IQR width/ω of k = 2π/L after 0.01|E| accepted switches (E286a post-hoc measure, now registered).
 energy: k_s ξ = 1 with E_loc at T ∈ {0.5, 1.0} from the 16×16 torus, 4 seeds, 200 N proposals.
Output: DATA/E294_reversible_kernel.json
"""
import json, os, math, sys, time
from collections import deque
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from relational_cp40 import G, step, Probe, metrics, bdist
from graph_tools_cp39 import torus, prism, switch_children, comps, e
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
INF = 10**6


def enumerate_labelled(n, E0):
    s0 = frozenset(E0); idx = {s0: 0}; order = [s0]; q = deque([s0])
    while q:
        s = q.popleft()
        for ch in switch_children(s):
            if ch not in idx: idx[ch] = len(order); order.append(ch); q.append(ch)
    return order, idx


def dist_all(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    D = np.full((n, n), INF, int)
    for s in range(n):
        D[s, s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if D[s, v] == INF: D[s, v] = D[s, u] + 1; q.append(v)
    return D


def eloc(n, edges):
    g = G(n, edges); return g.total_E()


def exact_family(name, n, E0, xis=(0.5, 1.0, 2.0), betas=(0.0, 1.0)):
    order, idx = enumerate_labelled(n, E0); M = len(order)
    Ds = [dist_all(n, s) for s in order]; En = np.array([eloc(n, s) for s in order]); conn = np.array([len(comps(n, s)) == 1 for s in order])
    rows, cols, lf, lr = [], [], [], []
    for i, s in enumerate(order):
        for ch in switch_children(s):
            j = idx[ch]; rem = list(s - ch); add = list(ch - s)
            f = sum(Ds[i][a, b] for a, b in add) - 2; r = sum(Ds[j][a, b] for a, b in rem) - 2
            rows.append(i); cols.append(j); lf.append(f); lr.append(r)
    rows, cols, lf, lr = map(np.array, (rows, cols, lf, lr))
    key = rows.astype(np.int64) * M + cols; order_k = np.argsort(key); rk = (cols.astype(np.int64) * M + rows)
    pos = np.searchsorted(key[order_k], rk); rev = order_k[pos]; assert np.all(key[rev] == rk), "every move must have its reverse"
    out = dict(family=name, n=n, states=M, moves=int(len(rows)), P_conn_uniform=float(conn.mean()))
    res = []
    for cap in ("inf", "N"):
        # cap "N": the span sum is capped at 2N − 2 (applied identically to ℓ_f and ℓ_r, so k_s stays symmetric)
        LF = (lf.astype(float) if cap == "inf" else np.minimum(lf, 2 * n - 2).astype(float))
        LR = (lr.astype(float) if cap == "inf" else np.minimum(lr, 2 * n - 2).astype(float))
        for xi in xis:
            for beta in betas:
                met = np.minimum(1.0, np.exp(-beta * (En[cols] - En[rows])))
                piB = np.exp(-beta * (En - En.min())); piB /= piB.sum()
                for kern in ("sym", "naive"):
                    k = np.exp(-(LF + LR) / (2 * xi)) if kern == "sym" else np.exp(-LF / xi)
                    rate = k * met; W = sp.csr_matrix((rate, (rows, cols)), shape=(M, M)); W.eliminate_zeros()   # zero rates must not count as edges
                    # detailed-balance residual w.r.t. Boltzmann: π_i W_ij − π_j W_ji over every move (reverse found by key lookup)
                    fw = piB[rows] * rate; bw = rate[rev] * piB[cols]
                    sc = fw + bw; db = float(np.max(np.abs(fw - bw)[sc > 0] / sc[sc > 0]))      # relative residual (scale-free)
                    # stationarity residual of Boltzmann itself: (π_B Q)_j / (π_B,j · exit rate_j), exact check independent of a linear solve
                    out_rate = np.asarray(W.sum(axis=1)).ravel(); inflow = W.T @ piB; srel = np.abs(inflow - piB * out_rate) / np.maximum(piB * out_rate, 1e-300)
                    stat_resid = float(np.max(srel[out_rate > 0]))
                    # communicating classes of the jump graph
                    nc, lab = sp.csgraph.connected_components(W, directed=True, connection="strong")
                    # stationary distribution on the class containing state 0 (the start graph)
                    cl = np.nonzero(lab == lab[0])[0]; Wc = W[cl][:, cl].tocsc()
                    Q = (Wc - sp.diags(np.asarray(Wc.sum(axis=1)).ravel())).T.tolil()
                    Q[0, :] = np.ones(len(cl)); bvec = np.zeros(len(cl)); bvec[0] = 1
                    Qc = Q.tocsc()
                    if len(cl) <= 4000:
                        pi = spl.spsolve(Qc, bvec); solver = "spsolve"
                    else:   # run 3 (direct SuperLU on 19 320 states) stalled on fill-in; ARPACK on the uniformised chain P = I + Q/λ (no factorisation)
                        oc = np.asarray(Wc.sum(axis=1)).ravel(); lam = 1.01 * oc.max()
                        PT = (sp.identity(len(cl)) + (Wc - sp.diags(oc)).T / lam).tocsr()
                        wv, vv = spl.eigs(PT, k=1, which="LM", tol=1e-14, maxiter=200000); pi = np.abs(vv[:, 0].real); solver = f"arpack(eig={wv[0].real:.15f})"
                    lin_resid = float(np.linalg.norm(Qc @ (pi / pi.sum()) - bvec) / max(np.linalg.norm(pi / pi.sum()), 1e-300))
                    pi = np.maximum(pi, 0); pi /= pi.sum()
                    piBc = piB[cl] / piB[cl].sum()
                    kl = float(np.sum(pi[pi > 0] * np.log(pi[pi > 0] / piBc[pi > 0])))
                    res.append(dict(cap=cap, xi=xi, beta=beta, kernel=kern, db_resid_vs_boltzmann=db, boltzmann_stationarity_resid=stat_resid, n_classes=int(nc),
                                    start_class_size=int(len(cl)), irreducible=bool(nc == 1), max_dev_pi_vs_boltz=float(np.max(np.abs(pi - piBc))),
                                    KL_pi_boltz=kl, P_conn_stationary=float(pi @ conn[cl]), P_conn_boltz=float(piBc @ conn[cl]), solver=solver, linear_resid=lin_resid))
                    print(name, res[-1], flush=True)
    out["rows"] = res
    # spectral gaps (symmetric kernel, capped, β = 0, irreducible) relative to uniform rates
    gaps = {}
    for xi in (0.5, 1.0, 2.0, None):
        k = np.ones(len(rows)) if xi is None else np.exp(-(np.minimum(lf, 2 * n - 2) + np.minimum(lr, 2 * n - 2)) / (2 * xi))
        W = sp.csr_matrix((k, (rows, cols)), shape=(M, M)); L = sp.diags(np.asarray(W.sum(axis=1)).ravel()) - W
        if M <= 4000:
            w = np.linalg.eigvalsh(L.toarray()); gap = float(np.sort(w)[1])
        else:
            # shift-invert stalled at 19 355 states (fill-in); ARPACK on the uniformised P = I − L/λ (agrees with LOBPCG to ~1e-12 in a probe)
            dg = np.asarray(W.sum(axis=1)).ravel(); lam = 1.01 * dg.max(); P = (sp.identity(M) - L / lam).tocsr()
            mu = spl.eigsh(P, k=2, which="LA", tol=1e-12, return_eigenvectors=False, maxiter=100000); gap = float(lam * (1 - np.sort(mu)[0]))
        gaps["inf" if xi is None else str(xi)] = gap
    out["gap"] = gaps; out["gap_ratio"] = {k: v / gaps["inf"] for k, v in gaps.items()}
    return out


def torus_run(args):
    L, kern, xi, seed, nprop, nrec = args
    rng = np.random.default_rng(29400 + 17 * seed + int(100 * xi) + (0 if kern == "uniform" else 7)); n, E = torus((L, L)); g = G(n, E)
    probe = Probe(g, np.random.default_rng(seed)); el = [g.edges()]; rows = []; st = {}
    for i in range(nprop + 1):
        if i % (nprop // nrec) == 0:
            m = metrics(g, probe, rng, full=(i % (nprop // 4) == 0 or i == nprop)); m.update(prop=i, accepted=st.get("acc", 0)); rows.append(m)
        if i == nprop: break
        step(g, rng, el, kernel=("uniform" if kern == "uniform" else "sym"), xi=xi, T=None, dcap=16, stats=st)
    return dict(L=L, kernel=kern, xi=xi, seed=seed, nprop=nprop, rows=rows, final=rows[-1])


def continuum_run(args):
    kern, xi, seed = args; L = 32; rng = np.random.default_rng(29450 + seed + (0 if kern == "uniform" else 100)); n, E = torus((L, L)); g = G(n, E)
    el = [g.edges()]; st = {}; target = int(round(0.01 * len(el[0]))); tries = 0
    while st.get("acc", 0) < target and tries < 10**7:
        tries += 1; step(g, rng, el, kernel=("uniform" if kern == "uniform" else "sym"), xi=xi, T=None, dcap=16, stats=st)
    A = np.zeros((n, n))
    for a, b in g.edges(): A[a, b] = A[b, a] = 1
    w, U = np.linalg.eigh(-A); xs = np.array([i // L for i in range(n)]); v = np.exp(1j * 2 * np.pi * xs / L) / math.sqrt(n)
    wt = np.abs(U.T @ v)**2; c = np.cumsum(wt) / wt.sum(); q1, q2, q3 = (w[np.searchsorted(c, q)] for q in (0.25, 0.5, 0.75))
    om = q2 - w[0]; width = (q3 - q1) / 2
    # unperturbed reference
    return dict(kernel=kern, xi=xi, seed=seed, accepted=st.get("acc", 0), proposals=tries, omega=float(om), width=float(width), ratio=float(width / om))


def energy_run(args):
    T, seed = args; L = 16; rng = np.random.default_rng(29470 + seed + int(10 * T)); n, E = torus((L, L)); g = G(n, E)
    probe = Probe(g, np.random.default_rng(seed)); el = [g.edges()]; st = {}; nprop = 200 * n
    for i in range(nprop): step(g, rng, el, kernel="sym", xi=1.0, T=T, dcap=16, stats=st)
    m = metrics(g, probe, rng); m.update(T=T, seed=seed, accepted=st.get("acc", 0))
    m["persist_E287c_style"] = bool(m["largest"] == 1.0 and m["mean_d_ratio"] >= 0.8); return m


if __name__ == "__main__":
    t0 = time.time(); part = sys.argv[1]; path = os.path.join(ROOT, "DATA", "E294_reversible_kernel.json")
    out = json.load(open(path)) if os.path.exists(path) else dict(experiment="E294")
    if part == "exact":
        ring = (8, {e(i, (i + 1) % 8) for i in range(8)}); cube = prism(4)
        out["exact"] = [exact_family("ring8", *ring), exact_family("cubic8", *cube)]
        ok_sym = all(r["db_resid_vs_boltzmann"] < 1e-12 for f in out["exact"] for r in f["rows"] if r["kernel"] == "sym")
        # "stationary distribution equals π_B to 1e-10": tested by the stationarity residual of π_B (relative, per state); the solved-π
        # deviation is reported alongside (limited by the conditioning of the sparse solve when rates span many decades)
        ok_sym_pi = all(r["boltzmann_stationarity_resid"] < 1e-10 for f in out["exact"] for r in f["rows"] if r["kernel"] == "sym" and r["irreducible"])
        naive_viol = all(r["db_resid_vs_boltzmann"] > 1e-8 for f in out["exact"] for r in f["rows"] if r["kernel"] == "naive")
        out["E294a"] = bool(ok_sym and naive_viol)
        irr_capN = all(r["irreducible"] for f in out["exact"] for r in f["rows"] if r["kernel"] == "sym" and r["cap"] == "N")
        irr_inf = all(r["irreducible"] for f in out["exact"] for r in f["rows"] if r["kernel"] == "sym" and r["cap"] == "inf")
        out["E294b_sym_stationary_is_boltzmann"] = bool(ok_sym_pi); out["E294b_irreducible_capN"] = bool(irr_capN); out["E294b_irreducible_uncapped"] = bool(irr_inf)
        out["E294b"] = bool(ok_sym_pi and irr_capN)
        print({k: out[k] for k in out if k.startswith("E294")}, flush=True)
    if part == "torus":
        jobs = [(32, "uniform", 0.0, s, 20 * 1024, 10) for s in range(3)] + [(32, "sym", xi, s, 20 * 1024, 10) for xi in (0.5, 1.0, 2.0) for s in range(3)]
        with Pool(4) as p: res = p.map(torus_run, jobs, chunksize=1)
        out["torus"] = res
        def ok(r): return r["final"]["mean_d_ratio"] >= 0.8 and r["final"]["spearman"] >= 0.9
        out["E294c_sym_xi05_pass"] = bool(all(ok(r) for r in res if r["kernel"] == "sym" and r["xi"] == 0.5))
        out["E294c_uniform_fails"] = bool(not any(ok(r) for r in res if r["kernel"] == "uniform"))
        out["E294c"] = bool(out["E294c_sym_xi05_pass"] and out["E294c_uniform_fails"])
        for r in res: print(r["kernel"], r["xi"], r["seed"], {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r["final"].items()}, flush=True)
        with Pool(4) as p: cr = p.map(continuum_run, [(k, x, s) for (k, x) in (("uniform", 0.0), ("sym", 0.5)) for s in range(3)])
        out["continuum"] = cr
        out["E294d"] = bool(all(r["ratio"] < 0.1 for r in cr if r["kernel"] == "sym") and all(r["ratio"] > 0.3 for r in cr if r["kernel"] == "uniform"))
        print("E294c", out["E294c"], "E294d", out["E294d"], [(r["kernel"], round(r["ratio"], 4)) for r in cr], flush=True)
    if part == "long":
        out["long_xi1"] = torus_run((32, "sym", 1.0, 0, 200 * 1024, 20)); print(out["long_xi1"]["final"], flush=True)
    if part == "energy":
        with Pool(4) as p: er = p.map(energy_run, [(T, s) for T in (0.5, 1.0) for s in range(4)])
        out["energy"] = er
        for r in er: print(r, flush=True)
    out["wall_s_" + part] = time.time() - t0
    out["H40_2"] = bool(out.get("E294a") and out.get("E294b") and out.get("E294c"))
    json.dump(out, open(path, "w"), indent=1, default=float)
