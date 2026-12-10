"""
CLAUDE-DNUM E271–E273 — large-N normalised geometry (S_N-symmetric sector on cycle types), geometry beyond cycles, continuum limit
(CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012, before this run).
E271 partition basis: |λ> = |O_λ|^{-1/2} Σ_{G of type λ} |G>, |O_λ| = N!/Π_l (2l)^{m_l} m_l!.  <λ'|A|λ> = sqrt(|O_λ|/|O_λ'|) n(λ→λ'),
 n = number of switch neighbours of one fixed G of type λ lying in type λ'. Single-cycle counts (E263): reversals l(l−3)/2,
 splits of an l-cycle into (d, l−d): l if 2d ≠ l, l/2 if 2d = l (d, l−d ≥ 3); merges of two cycles: 2 l1 l2. Degree = reversals + splits + merges (= N(N−4) only for the N-cycle, N ≥ 5).
Output: DATA/E271_273_extensive_geometry.json
"""
import json, os, math, sys, time
from collections import Counter
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.special import exp1
from scipy.integrate import quad
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def partitions3(N, mn=3):
    if N == 0: yield (); return
    for l in range(mn, N + 1):
        if N - l == 0 or N - l >= l:
            for r in partitions3(N - l, l): yield (l,) + r


def log_orbit(lam, N):
    s = math.lgamma(N + 1)
    for l, m in Counter(lam).items(): s -= m * math.log(2 * l) + math.lgamma(m + 1)
    return s


def sym_sector(N, kind="A"):
    P = list(partitions3(N)); ix = {p: i for i, p in enumerate(P)}; lo = np.array([log_orbit(p, N) for p in P])
    rows, cols, vals = [], [], []; diag = np.zeros(len(P)); deg = np.zeros(len(P))
    for i, lam in enumerate(P):
        cnt = Counter(lam); rev = sum(l * (l - 3) / 2 for l in lam); diag[i] = rev
        targets = Counter()
        for l, m in cnt.items():                            # splits
            for d in range(3, l // 2 + 1):
                if l - d < 3: continue
                n = (l if 2 * d != l else l // 2) * m
                new = list(lam); new.remove(l); new += [d, l - d]; targets[tuple(sorted(new))] += n
        ls = sorted(cnt)
        for a in range(len(ls)):                            # merges
            for b in range(a, len(ls)):
                l1, l2 = ls[a], ls[b]
                pairs = cnt[l1] * cnt[l2] if l1 != l2 else cnt[l1] * (cnt[l1] - 1) // 2
                if pairs == 0: continue
                new = list(lam); new.remove(l1); new.remove(l2); new.append(l1 + l2)
                targets[tuple(sorted(new))] += 2 * l1 * l2 * pairs
        deg[i] = rev + sum(targets.values())
        for t, n in targets.items():
            j = ix[t]; rows.append(j); cols.append(i); vals.append(math.exp(0.5 * (lo[i] - lo[j])) * n)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(len(P), len(P))) + sp.diags(diag)
    return P, lo, A, deg


def observables(P, N, psi):
    p = psi**2; p /= p.sum()
    conn = sum(pi for pi, lam in zip(p, P) if len(lam) == 1)
    larg = sum(pi * max(lam) / N for pi, lam in zip(p, P))
    micro = sum(pi for pi, lam in zip(p, P) if min(lam) <= 4)
    ncomp = sum(pi * len(lam) for pi, lam in zip(p, P))
    return dict(P_conn=float(conn), largest=float(larg), micro=float(micro), ncomp=float(ncomp), PR_types=float(1 / np.sum(p * p)))


def e271(Ns_fit, Ns_hold, K0=1.0):
    out = {}
    for N in Ns_fit + Ns_hold:
        t0 = time.time(); P, lo, A, deg = sym_sector(N)
        res = {}
        for kind in ("A", "L"):
            H = -(K0 / N) * A if kind == "A" else (K0 / N) * (sp.diags(deg) - A)
            n = H.shape[0]
            if n < 400:
                ev, U = np.linalg.eigh(H.toarray()); ev2 = ev[:2]; psi = U[:, 0]
            else:
                ev2, U = eigsh(H.tocsc(), k=2, which="SA", tol=1e-12); o = np.argsort(ev2); ev2 = ev2[o]; psi = U[:, o[0]]
            psi = np.abs(psi); ob = observables(P, N, psi); ob.update(E0_per_N=float(ev2[0] / N), gap=float(ev2[1] - ev2[0]))
            if kind == "L":                                  # exact uniform-labeled prediction
                w = np.exp(lo - lo.max()); w /= w.sum()
                ob["uniform_P_conn"] = float(sum(x for x, lam in zip(w, P) if len(lam) == 1))
                ob["uniform_largest"] = float(sum(x * max(lam) / N for x, lam in zip(w, P)))
            res[kind] = ob
        res["dim"] = len(P); res["sec"] = time.time() - t0; out[N] = res
        print("E271", N, len(P), {k: (round(v["P_conn"], 6), round(v["largest"], 6), round(v["gap"], 6)) for k, v in res.items() if isinstance(v, dict)}, round(res["sec"], 1), flush=True)
    return out


def labeled_check(Nmax=9):
    from E263_265_switch_combinatorics import labeled_space, components
    rows = []
    for N in range(6, Nmax + 1):
        order, A = labeled_space(N); deg = np.asarray(A.sum(axis=0)).ravel()
        comps = [components(G, N) for G in order]
        P, lo, As, degs = sym_sector(N)
        for kind in ("A", "L"):
            H = -A if kind == "A" else sp.diags(deg) - A; Hs = -As if kind == "A" else sp.diags(degs) - As
            evl, U = eigsh(H.astype(float).tocsc(), k=1, which="SA", tol=1e-13) if A.shape[0] > 500 else np.linalg.eigh(H.toarray())
            psi = np.abs(U[:, 0]); p = psi**2 / np.sum(psi**2)
            pc = float(sum(x for x, c in zip(p, comps) if len(c) == 1))
            evs, Us = np.linalg.eigh(Hs.toarray()); ps = Us[:, 0]**2
            pcs = float(sum(x for x, lam in zip(ps, P) if len(lam) == 1))
            rows.append(dict(N=N, kind=kind, E0_labeled=float(np.min(evl)), E0_sym=float(evs[0]), Pconn_labeled=pc, Pconn_sym=pcs))
    ok = all(abs(r["E0_labeled"] - r["E0_sym"]) < 1e-9 and abs(r["Pconn_labeled"] - r["Pconn_sym"]) < 1e-9 for r in rows)
    return rows, ok


def pd_mean_largest(theta):
    f = lambda x: math.exp(-x - theta * exp1(x)) if x > 0 else 0.0
    return quad(f, 0, np.inf, limit=400)[0]


def fit_models(Ns, ys):
    Ns = np.array(Ns, float); ys = np.array(ys, float); res = {}
    # M1: y = c + a/N ; M2: y = a N^-1/2 (+ b N^-1) ; M3: y = a exp(-N/xi)
    A1 = np.vstack([np.ones_like(Ns), 1 / Ns]).T; c1 = np.linalg.lstsq(A1, ys, rcond=None)[0]
    A2 = np.vstack([Ns**-0.5, 1 / Ns]).T; c2 = np.linalg.lstsq(A2, ys, rcond=None)[0]
    c3 = np.polyfit(Ns, np.log(np.maximum(ys, 1e-300)), 1)
    res["M1"] = lambda N, c=c1: c[0] + c[1] / N; res["M2"] = lambda N, c=c2: c[0] * N**-0.5 + c[1] / N
    res["M3"] = lambda N, c=c3: math.exp(c[1] + c[0] * N)
    return res, dict(M1=c1.tolist(), M2=c2.tolist(), M3=c3.tolist())


# ---------------- E272 ----------------
def torus_edges(L):
    E = set()
    for x in range(L):
        for y in range(L):
            u = x * L + y
            for v in (((x + 1) % L) * L + y, x * L + (y + 1) % L): E.add((min(u, v), max(u, v)))
    return E


def comps_general(E, n):
    adj = [[] for _ in range(n)]
    for a, b in E: adj[a].append(b); adj[b].append(a)
    seen = [False] * n; out = []
    for s in range(n):
        if seen[s]: continue
        st = [s]; seen[s] = True; k = 0
        while st:
            u = st.pop(); k += 1
            for w in adj[u]:
                if not seen[w]: seen[w] = True; st.append(w)
        out.append(k)
    return sorted(out), adj


def torus_separation(L):
    """explicit L switches separating columns [0, L/2) from [L/2, L) (L even >= 6)"""
    E = set(torus_edges(L)); h = L // 2; n = L * L
    for y in range(L):
        a, b = (h - 1) * L + y, h * L + y; c, d = (L - 1) * L + y, 0 * L + y
        e1, e2 = (min(a, b), max(a, b)), (min(c, d), max(c, d))
        n1, n2 = (min(a, d), max(a, d)), (min(b, c), max(b, c))
        assert e1 in E and e2 in E and n1 not in E and n2 not in E
        E -= {e1, e2}; E |= {n1, n2}
    c, adj = comps_general(E, n)
    return dict(L=L, switches=L, components=c, regular=bool(all(len(x) == 4 for x in adj)), simple=len(E) == 2 * n)


def min_cut_bruteforce_L4():
    E = list(torus_edges(4)); n = 16; best = {}
    for mask in range(1, 1 << n):
        s = bin(mask).count("1")
        if s > 8: continue
        cut = sum(1 for a, b in E if ((mask >> a) & 1) != ((mask >> b) & 1))
        if s not in best or cut < best[s]: best[s] = cut
    return best


def random_regular(n, d, rng):
    while True:
        stubs = np.repeat(np.arange(n), d); rng.shuffle(stubs); E = set(); ok = True
        for i in range(0, len(stubs), 2):
            a, b = int(stubs[i]), int(stubs[i + 1])
            if a == b or (min(a, b), max(a, b)) in E: ok = False; break
            E.add((min(a, b), max(a, b)))
        if ok: return E


def graph_metrics(E, n, rng, nsrc=20):
    A = np.zeros((n, n))
    for a, b in E: A[a, b] = A[b, a] = 1
    Lap = np.diag(A.sum(1)) - A; ev = np.linalg.eigvalsh(Lap)
    ts = np.logspace(-0.5, 1.5, 21); Pt = np.array([np.mean(np.exp(-ev * t)) for t in ts])
    ds = -2 * np.gradient(np.log(Pt), np.log(ts))
    adj = [[] for _ in range(n)]
    for a, b in E: adj[a].append(b); adj[b].append(a)
    balls = []
    for s in rng.choice(n, size=min(nsrc, n), replace=False):
        dist = {int(s): 0}; fr = [int(s)]
        while fr:
            nf = []
            for u in fr:
                for w in adj[u]:
                    if w not in dist: dist[w] = dist[u] + 1; nf.append(w)
            fr = nf
        dm = max(dist.values()); balls.append([sum(1 for v in dist.values() if v <= r) for r in range(dm + 1)])
    rmax = min(len(b) for b in balls); B = np.array([b[:rmax] for b in balls], float)
    rr = np.arange(1, max(2, rmax // 2 + 1)); growth = float(np.polyfit(np.log(rr), np.log(B.mean(0)[rr]), 1)[0]) if len(rr) >= 2 else None
    return dict(lambda2=float(ev[1]), ds_curve=ds.tolist(), ds_mid=float(ds[10]), ball_mean=B.mean(0).tolist(), ball_cv=float(np.mean(B.std(0)[1:] / B.mean(0)[1:])),
                growth_exponent=growth, TrA4=float(np.trace(np.linalg.matrix_power(A, 4))))


def e272():
    out = {}
    out["torus_constructions"] = [torus_separation(L) for L in range(6, 17, 2)]
    out["torus_L4_min_cut_by_size"] = min_cut_bruteforce_L4()
    rng = np.random.default_rng(272); rr = []
    for n in (64, 128, 256, 512, 1024):
        lam = []; dsm = []; gro = []
        for _ in range(10 if n <= 256 else 4):
            E = random_regular(n, 4, rng); m = graph_metrics(E, n, rng, nsrc=10); lam.append(m["lambda2"]); dsm.append(m["ds_mid"]); gro.append(m["growth_exponent"])
        cutlb = np.mean(lam) * (n / 4) * (3 * n / 4) / n
        rr.append(dict(n=n, lambda2_mean=float(np.mean(lam)), cut_lower_bound_quarter=float(cutlb), switch_lower_bound=float(math.ceil(cutlb / 2)),
                       ds_mid=float(np.mean(dsm)), growth=float(np.mean([g for g in gro if g is not None]))))
        print("E272 rr", rr[-1], flush=True)
    out["random_4_regular"] = rr
    tor = []
    for L in (4, 8, 16, 32):
        m = graph_metrics(torus_edges(L), L * L, rng); m["L"] = L
        # isotropy: axis vs diagonal reach at graph distance r (ball counts along directions)
        tor.append({k: m[k] for k in ("L", "lambda2", "ds_mid", "growth_exponent", "ball_cv", "TrA4")})
        print("E272 torus", tor[-1], flush=True)
    out["torus"] = tor
    # isotropy of the graph metric on the torus: Euclidean radius of the graph sphere along axis vs diagonal
    out["torus_isotropy_note"] = "L1 (taxicab) metric: graph sphere of radius r reaches Euclidean distance r along axes and r/sqrt2 along diagonals: anisotropy ratio sqrt2 at all scales"
    out["E272a"] = bool(all(c["components"][0] == c["components"][-1] == (c["L"]**2) // 2 and len(c["components"]) == 2 and c["regular"] and c["simple"] for c in out["torus_constructions"])
                       and out["torus_L4_min_cut_by_size"][4] == 8 and out["torus_L4_min_cut_by_size"][8] == 8 and all(rr[i + 1]["switch_lower_bound"] > rr[i]["switch_lower_bound"] for i in range(len(rr) - 1)))
    return out


# ---------------- E273 ----------------
def e273(N=1000, reps=30, ps=(0.001, 0.01, 0.05)):
    rng = np.random.default_rng(273); out = {}
    ks = 2 * np.pi * np.array([1, 2, 4, 8, 16, 32, 64, 128]) / N
    for p in ps:
        G2 = []; W = []
        for _ in range(reps):
            E = set((i, (i + 1) % N) if i < (i + 1) % N else ((i + 1) % N, i) for i in range(N)); ns = int(round(p * N)); done = 0
            while done < ns:
                El = list(E); e1 = El[rng.integers(len(El))]; e2 = El[rng.integers(len(El))]; a, b = e1; c, d = e2
                if len({a, b, c, d}) < 4: continue
                n1, n2 = (min(a, c), max(a, c)), (min(b, d), max(b, d))
                if n1 in E or n2 in E: continue
                E -= {e1, e2}; E |= {n1, n2}; done += 1
            A = np.zeros((N, N))
            for a, b in E: A[a, b] = A[b, a] = 1
            H = -A; x = np.arange(N)
            rowm, roww = [], []
            for k in ks:
                v = np.exp(1j * k * x) / math.sqrt(N); Hv = H @ v
                m = float(np.real(np.vdot(v, Hv))); var = float(np.real(np.vdot(Hv, Hv)) - m * m)
                rowm.append(m); roww.append(math.sqrt(max(var, 0)))
            G2.append(rowm); W.append(roww)
        G2 = np.array(G2); W = np.array(W)
        om = G2.mean(0) + 2.0                           # dispersion relative to band bottom (k = 0 exact eigenvalue -2)
        out[str(p)] = dict(k=ks.tolist(), omega=om.tolist(), Gamma=W.mean(0).tolist(), ratio=(W.mean(0) / np.maximum(om, 1e-15)).tolist(),
                           clean_omega=(2 - 2 * np.cos(ks)).tolist())
        print("E273", p, np.round(W.mean(0) / om, 3).tolist(), flush=True)
    out["E273a"] = bool(all(v["ratio"][0] > 1 for v in out.values()))
    # crossover k_c where Gamma = omega
    for p in ps:
        r = np.array(out[str(p)]["ratio"]); k = np.array(out[str(p)]["k"]); i = np.argmax(r < 1) if np.any(r < 1) else None
        out[str(p)]["k_c_first_underdamped"] = float(k[i]) if i is not None else None
    return out


if __name__ == "__main__":
    t0 = time.time(); part = sys.argv[1] if len(sys.argv) > 1 else "all"; path = os.path.join(ROOT, "DATA", "E271_273_extensive_geometry.json")
    out = json.load(open(path)) if os.path.exists(path) else dict(experiment="E271-E273")
    if part in ("all", "e271"):
        rows, ok = labeled_check(); out["E271_labeled_check"] = rows; out["E271_crosscheck"] = ok; print("crosscheck", ok, flush=True)
        fitN = [12, 16, 20, 24, 28, 32, 36, 40]; hold = [44, 48, 52, 56, 60]
        res = e271(fitN, hold); out["E271"] = {str(k): v for k, v in res.items()}
        pd = pd_mean_largest(0.5); out["PD_half_mean_largest"] = pd; out["PD_one_mean_largest"] = pd_mean_largest(1.0)
        out["E271a"] = bool(all(abs(res[N]["L"]["P_conn"] - res[N]["L"]["uniform_P_conn"]) < 1e-9 and abs(res[N]["L"]["largest"] - res[N]["L"]["uniform_largest"]) < 1e-9 for N in res))
        fits = {}
        for obs in ("P_conn", "one_minus_largest"):
            y = lambda N: res[N]["A"]["P_conn"] if obs == "P_conn" else 1 - res[N]["A"]["largest"]
            models, coef = fit_models(fitN, [y(N) for N in fitN])
            fits[obs] = dict(coef=coef, held=[{m: dict(N=N, pred=float(f(N)), obs=y(N), rel=float(abs(f(N) - y(N)) / max(abs(y(N)), 1e-300))) for m, f in models.items()} for N in hold])
            fits[obs]["pass"] = {m: bool(all(h[m]["rel"] < 0.05 for h in fits[obs]["held"])) for m in models}
        out["E271b_fits"] = fits; print(json.dumps({k: v["pass"] for k, v in fits.items()}), flush=True)
    if part in ("all", "e272"):
        out["E272"] = e272()
    if part in ("all", "e273"):
        out["E273"] = e273()
    out["wall_s_" + part] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
