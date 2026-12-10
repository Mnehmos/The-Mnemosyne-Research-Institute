"""
CLAUDE-DNUM E251–E254 — connectivity audit, normalisation, density structure and normalised atlas of the projected hard-core
boson graph model (CP37; criteria registered in CLAUDE/VALIDATION/CP37_preregistration.md, commit c64bde0, before this run).
Exact S_N-symmetric-sector orbit model imported from E245 (orbit_model / transitions); nothing re-derived from summaries.

Variants (K0 = 1):  A  H = −K0 A_sw − t H_hop              (unnormalised, E245)
                    B  H = −(K0/N) A_sw − t H_hop          (normalised adjacency)
                    C  H = (K0/N)(D − A_sw) − t H_hop      (normalised Laplacian; D(G) = switch row total)
                    D  H = −t H_hop (matter only)          E  H = −K0 A_sw (geometry only)
Crossover t*: P(all cycles are squares) = 1/2 (E245 definition).
E251a P_sq, P_conn at N = 16, t/K = 100 (A) reproduce 0.0028754876, 0.3980483948 to 1e-9; E251b component statistics reported;
E251c H37-3 true iff P_sq < 0.01 and P_conn < 0.5 there.
E252a t*_B = t*_A / N; E252b orbit D equals N(N−4) + 3n3 + 2n4 for every orbit and 0 ≤ E0(C) − K0(N−4) − E0(B) ≤ K0;
E252c energy-density difference ≤ K0/N; state difference (fidelity, ΔP_sq) reported.
E253a −E(l,m) ≤ l/√2 for l ≤ 2000 with equality only at (4,2); E253b ρ ≤ 1/3 optimum −2m, degenerate (DP, N ≤ 60), ρ ≥ 2/3
optimum −2(N−m); E253c lower hull vertices C3¹, C4², C3² (l ≤ 200); E253d m = 2: two rings −4 vs one ring −4cos(π/N);
E253e corrected D3: ΔE = 4 − 4cos(π/N).
E254 M1 a + b/N, M2 a + b ln N, M3 a N^c fitted to t*_B(8, 12, 16), frozen, tested on held-out N = 20 (retain if within 5 %);
E254a t*_B(20) < 1.25 t*_B(16); E254b fixed m = 2, N = 8–28, P_conn > 0.5 at t/K0 = 10 (variant B); E254c |t*_C − t*_B|/t*_B < 0.2.
Output: DATA/E251_254_normalized_geometry.json
"""
import json, os, sys, time, math, pickle, itertools
from functools import lru_cache
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq, curve_fit
sys.path.insert(0, os.path.dirname(__file__))
from E245_finite_coupling_half_filling import transitions, symm, canon
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CACHE = os.environ.get("E251_CACHE", "/tmp/e251_cache")


def orbit_model_D(N, m):
    """E245 orbit_model plus the switch row total D(orbit) (sum of unsymmetrised switch counts)."""
    os.makedirs(CACHE, exist_ok=True); fn = os.path.join(CACHE, f"orb_{N}_{m}.pkl")
    if os.path.exists(fn): return pickle.load(open(fn, "rb"))
    start = canon([[1] * m + [0] * (N - m)])
    idx = {start: 0}; order = [start]; rows = []; k = 0
    while k < len(order):
        st = order[k]; sw, hp = transitions(N, st); rows.append((sw, hp))
        for q in list(sw) + list(hp):
            if q not in idx: idx[q] = len(order); order.append(q)
        k += 1
    n = len(order); r1, c1, v1, r2, c2, v2 = [], [], [], [], [], []
    for p, (sw, hp) in enumerate(rows):
        for q, c in sw.items(): r1.append(p); c1.append(idx[q]); v1.append(c)
        for q, c in hp.items(): r2.append(p); c2.append(idx[q]); v2.append(c)
    Bs = sps.csr_matrix((v1, (r1, c1)), shape=(n, n)); Bh = sps.csr_matrix((v2, (r2, c2)), shape=(n, n))
    D = np.array([sum(sw.values()) for sw, _ in rows], float)
    res = (order, symm(Bs), symm(Bh), D); pickle.dump(res, open(fn, "wb")); return res


def ham(model, variant, t, K0=1.0):
    order, Ss, Sh, D = model; N = sum(len(b) for b in order[0])
    if variant == "A": return -(K0 * Ss + t * Sh)
    if variant == "B": return -((K0 / N) * Ss + t * Sh)
    if variant == "C": return (K0 / N) * (sps.diags(D) - Ss) - t * Sh
    if variant == "D": return -t * Sh
    if variant == "E": return -K0 * Ss
    raise ValueError(variant)


def lowest(H, k=2):
    if H.shape[0] < 500:
        ev, V = np.linalg.eigh(H.toarray()); return ev[:k], V[:, :k]
    ev, V = eigsh(H.tocsc(), k=k, which="SA", tol=1e-12, maxiter=1000000); o = np.argsort(ev); return ev[o], V[:, o]


def observables(model, psi, t, variant):
    order, Ss, Sh, D = model; N = sum(len(b) for b in order[0]); p = psi**2
    ncomp = np.array([len(st) for st in order]); lmax = np.array([max(len(b) for b in st) for st in order]) / N
    sq = np.array([all(len(b) == 4 for b in st) for st in order]); conn = ncomp == 1
    n3 = np.array([sum(len(b) == 3 for b in st) for st in order]); n4 = np.array([sum(len(b) == 4 for b in st) for st in order])
    size_w = {}
    for st, w in zip(order, p):
        for b in st: size_w[len(b)] = size_w.get(len(b), 0.0) + w * len(b) / N
    frac_gt = {}
    for f in (0.10, 0.25, 0.50):
        frac_gt[str(f)] = float(sum(w * sum(len(b) for b in st if len(b) > f * N) / N for st, w in zip(order, p)))
    # matter correlations: probability that the two particles-or-holes structure is "2 per square" etc. kept minimal and explicit
    sq2 = np.array([all(len(b) == 4 and sum(b) == 2 for b in st) for st in order])
    return dict(P_connected=float(p[conn].sum()), P_squares=float(p[sq].sum()), P_squares_2each=float(p[sq2].sum()),
                E_ncomp=float(p @ ncomp), E_largest_frac=float(p @ lmax), size_weighted={str(k): float(v) for k, v in sorted(size_w.items())},
                frac_vertices_in_components_gt=frac_gt, E_n3=float(p @ n3), E_n4=float(p @ n4),
                hop_energy=float(-psi @ (Sh @ psi)), switch_adjacency=float(psi @ (Ss @ psi)), E_D=float(p @ D))


def ground(model, variant, t, K0=1.0, gap=True):
    ev, V = lowest(ham(model, variant, t, K0), 2 if gap else 1); psi = V[:, 0] * np.sign(V[:, 0].sum())
    out = dict(variant=variant, t=t, E0=float(ev[0]), gap=float(ev[1] - ev[0]) if gap else None)
    out.update(observables(model, psi, t, variant)); return out, psi


def tstar(model, variant, lo=-3, hi=5):
    f = lambda lt: ground(model, variant, 10**lt, gap=False)[0]["P_squares"] - 0.5
    try: return 10**brentq(f, lo, hi, xtol=1e-6)
    except ValueError: return None


# ---------------- E253 analytic / DP
def Er(l, m): return 0.0 if m in (0, l) else -2 * math.sin(math.pi * m / l) / math.sin(math.pi / l)


def dp_energy(Nmax):
    """f[n][k] = min energy of a 2-regular simple graph on n vertices (cycles l >= 3) carrying k bosons (n = 0 allowed)."""
    INF = math.inf; f = [[INF] * (Nmax + 1) for _ in range(Nmax + 1)]; f[0][0] = 0.0
    for n in range(3, Nmax + 1):
        for k in range(0, n + 1):
            best = INF
            for l in range(3, n + 1):
                r = n - l
                if 0 < r < 3: continue
                for mm in range(max(0, k - r), min(l, k) + 1):
                    e = f[r][k - mm] + Er(l, mm)
                    if e < best: best = e
            f[n][k] = best
    return f


def partitions_min3(n, lmin=3):
    if n == 0: yield (); return
    for l in range(lmin, n + 1):
        if 0 < n - l < 3: continue
        for rest in partitions_min3(n - l, l): yield (l,) + rest


def optimal_multisets(N, m, emin):
    """exact enumeration (small N): all multisets {(l_i, m_i)} with energy emin (tolerance 1e-9)."""
    res = set()
    for part in partitions_min3(N):
        def rec(i, k, acc, e):
            if i == len(part):
                if k == 0 and abs(e - emin) < 1e-9: res.add(tuple(sorted(acc)))
                return
            for mm in range(0, min(part[i], k) + 1): rec(i + 1, k - mm, acc + [(part[i], mm)], e + Er(part[i], mm))
        rec(0, m, [], 0.0)
    return res


def e253():
    out = {}
    worst = max((-Er(l, m) - l / math.sqrt(2), l, m) for l in range(3, 2001) for m in range(0, l + 1))
    eq = [(l, m) for l in range(3, 2001) for m in range(l + 1) if abs(-Er(l, m) - l / math.sqrt(2)) < 1e-12]
    out["E253a"] = dict(max_violation=worst[0], at=worst[1:], equality=eq, ok=bool(worst[0] <= 1e-12 and eq == [(4, 2)]))
    f = dp_energy(60); okb = True; rows = []
    for N in range(6, 61):
        for m in range(0, N + 1):
            rho = m / N
            if not (rho <= 1 / 3 or rho >= 2 / 3): continue
            target = 0.0 if m == N else (-2 * m if rho <= 1 / 3 else -2 * (N - m))
            okb &= abs(f[N][m] - target) < 1e-9
    # degeneracy: exact enumeration N <= 24; constructive pair for all N <= 60, 2 <= m < N/3
    enum = []
    for N in range(6, 25):
        for m in range(1, N // 3 + 1):
            S = optimal_multisets(N, m, -2.0 * m); enum.append(dict(N=N, m=m, rho=m / N, n_optimal=len(S), example=max(S, key=lambda s: max(x[0] for x in s))))
    cons_ok = True
    for N in range(6, 61):
        for m in range(1, N + 1):
            if not (N - 3 * m >= 2): continue
            A_ = [(N - 3 * (m - 1), 1)] + [(3, 1)] * (m - 1)
            B_ = [(N // m + (1 if i < N % m else 0), 1) for i in range(m)]
            C_ = [(3, 1)] * m + ([(N - 3 * m, 0)] if N - 3 * m >= 3 else [])
            cands = [tuple(sorted(c)) for c in (A_, B_, C_) if sum(x[0] for x in c) == N and all(x[0] >= 3 for x in c)]
            ok_e = all(abs(sum(Er(l, k) for l, k in c) + 2 * m) < 1e-12 for c in cands)
            cons_ok &= ok_e and len(set(cands)) >= 2
    unique_at_third = all(r["n_optimal"] == 1 for r in enum if abs(r["rho"] - 1 / 3) < 1e-12)
    degenerate_below = all((r["n_optimal"] == 1) == (r["N"] - 3 * r["m"] in (0, 1)) for r in enum)
    out["E253b"] = dict(ok=bool(okb), enumeration_N_le_24=[r for r in enum if r["N"] in (12, 18, 24)], degenerate_for_rho_lt_third_enum=bool(degenerate_below), uniqueness_rule="optimum (-2m) unique as a multiset iff N - 3m in {0, 1} (exact enumeration N <= 24); degenerate for N - 3m >= 2 (constructive, N <= 60)",
                        constructive_degeneracy_N_le_60=bool(cons_ok), unique_at_rho_third=bool(unique_at_third),
                        note="registered wording 'rho <= 1/3 degenerate' is corrected: the -2m optimum is unique iff N - 3m in {0, 1} (all triangles, or triangles plus one square), degenerate iff N - 3m >= 2")
    pts = sorted({(m / l, Er(l, m) / l) for l in range(3, 201) for m in range(l + 1)})
    hull = []
    for P in pts:
        while len(hull) >= 2 and (hull[-1][0] - hull[-2][0]) * (P[1] - hull[-2][1]) - (hull[-1][1] - hull[-2][1]) * (P[0] - hull[-2][0]) <= 1e-15:
            hull.pop()
        hull.append(P)
    out["E253c"] = dict(lower_hull=hull, ok=bool(len(hull) == 5 and abs(hull[1][0] - 1 / 3) < 1e-12 and abs(hull[2][0] - 0.5) < 1e-12
                                                   and abs(hull[3][0] - 2 / 3) < 1e-12 and abs(hull[2][1] + 1 / math.sqrt(2)) < 1e-12))
    d = []
    for N in range(6, 61):
        two = Er(N // 2, 1) + Er(N - N // 2, 1)
        d.append(dict(N=N, dp=f[N][2], two_extensive_rings=two, one_ring=Er(N, 2), dE=Er(N, 2) + 4, D3=4 - 4 * math.cos(math.pi / N)))
    out["E253d"] = dict(rows=d, ok=bool(all(abs(r["dp"] + 4) < 1e-12 and abs(r["two_extensive_rings"] + 4) < 1e-12 for r in d)))
    out["E253e"] = dict(ok=bool(all(abs(r["dE"] - r["D3"]) < 1e-12 for r in d)), corrected="ΔE = 4 − 4cos(π/N) > 0")
    return out


M = {"M1": (lambda N, a, b: a + b / N, (1, 1)), "M2": (lambda N, a, b: a + b * np.log(N), (1, 1)), "M3": (lambda N, a, c: a * N**c, (1, 0.1))}


if __name__ == "__main__":
    T0 = time.time(); out = dict(experiment="E251-E254"); v = {}
    models = {}
    for N in (8, 12, 16):
        models[N] = orbit_model_D(N, N // 2); print("orbits", N, len(models[N][0]), round(time.time() - T0, 1), flush=True)
    # ---- E251
    g16, _ = ground(models[16], "A", 100.0)
    v["E251a"] = bool(abs(g16["P_squares"] - 0.0028754876) < 1e-9 and abs(g16["P_connected"] - 0.3980483948) < 1e-9)
    v["E251c_H37_3"] = bool(g16["P_squares"] < 0.01 and g16["P_connected"] < 0.5)
    out["E251"] = {str(N): ground(models[N], "A", 100.0)[0] for N in models}; print("E251", json.dumps(out["E251"]["16"])[:600], flush=True)
    # ---- E252
    chkD = {}
    for N in models:
        order, _, _, D = models[N]
        f = np.array([N * (N - 4) + 3 * sum(len(b) == 3 for b in st) + 2 * sum(len(b) == 4 for b in st) for st in order])
        chkD[str(N)] = float(np.max(np.abs(D - f)))
    tsA = {N: tstar(models[N], "A") for N in models}; tsB = {N: tstar(models[N], "B") for N in models}; tsC = {N: tstar(models[N], "C") for N in models}
    print("t*", tsA, tsB, tsC, flush=True)
    v["E252a"] = bool(all(abs(tsB[N] - tsA[N] / N) / tsB[N] < 1e-4 for N in models))
    off = []; dens = []
    for N in models:
        for t in (0.1, 1.0, 3.0, 10.0, 30.0):
            gB, pB = ground(models[N], "B", t); gC, pC = ground(models[N], "C", t)
            delta = gC["E0"] - (N - 4) - gB["E0"]
            off.append(dict(N=N, t=t, E0_B=gB["E0"], E0_C=gC["E0"], residual_offset=delta, fidelity=float(abs(pB @ pC)),
                            dP_squares=gC["P_squares"] - gB["P_squares"], dP_connected=gC["P_connected"] - gB["P_connected"]))
            dens.append(abs(delta) / N)
    v["E252b"] = bool(max(chkD.values()) == 0 and all(-1e-9 <= r["residual_offset"] <= 1 + 1e-9 for r in off))
    v["E252c"] = bool(all(d <= 1 / r["N"] + 1e-12 for d, r in zip(dens, off)))
    out["E252"] = dict(D_formula_max_dev=chkD, offsets=off, tstar_A=tsA, tstar_B=tsB, tstar_C=tsC)
    # ---- E253
    out["E253"] = e253(); v.update({k: out["E253"][k]["ok"] for k in ("E253a", "E253b", "E253c", "E253d", "E253e")})
    v["E253b_degenerate_rho_lt_third"] = bool(out["E253"]["E253b"]["degenerate_for_rho_lt_third_enum"] and out["E253"]["E253b"]["constructive_degeneracy_N_le_60"]); v["E253b_unique_at_third"] = out["E253"]["E253b"]["unique_at_rho_third"]; print("E253", {k: v[k] for k in v if k.startswith("E253")}, flush=True)
    # ---- E254 fits on N = 8, 12, 16 (frozen before N = 20)
    Ns = np.array([8.0, 12.0, 16.0]); fits = {}
    for var, ts in (("B", tsB), ("C", tsC)):
        y = np.array([ts[8], ts[12], ts[16]])
        for k, (f, p0) in M.items():
            p, _ = curve_fit(f, Ns, y, p0=p0, maxfev=20000); fits[f"{var}_{k}"] = dict(params=[float(x) for x in p], pred20=float(f(20.0, *p)))
    out["E254_fits_frozen"] = fits; json.dump(fits, open(os.path.join(CACHE, "fits_frozen.json"), "w"))
    print("frozen fits", json.dumps(fits), flush=True)
    # ---- atlas N = 8, 12, 16 (half filling)
    atlas = []
    for N in models:
        for var in "ABCE":
            for t in ([0.0] if var == "E" else [0.1, 0.3, 1, 3, 10, 30, 100]):
                g, _ = ground(models[N], var, t); g["N"] = N; atlas.append(g)
        gD, _ = ground(models[N], "D", 1.0); gD["N"] = N; atlas.append(gD)
    # ---- fixed m = 2 (N = 8..28), variant B and C at t/K0 = 10 and crossover
    fixm = []
    for N in range(8, 29, 2):
        mod = orbit_model_D(N, 2)
        for var in "BC":
            g, _ = ground(mod, var, 10.0); g.update(N=N, n_orbits=len(mod[0])); fixm.append(g)
        print("m=2", N, len(mod[0]), round(fixm[-2]["P_connected"], 4), round(fixm[-1]["P_connected"], 4), flush=True)
    v["E254b"] = bool(all(r["P_connected"] > 0.5 for r in fixm if r["variant"] == "B"))
    out.update(atlas=atlas, fixed_m2=fixm)
    # ---- held-out N = 20
    if "--no20" not in sys.argv:
        m20 = orbit_model_D(20, 10); print("orbits 20", len(m20[0]), round(time.time() - T0, 1), flush=True)
        tB20 = tstar(m20, "B"); tC20 = tstar(m20, "C"); tsB[20] = tB20; tsC[20] = tC20
        held = {k: dict(pred=f["pred20"], obs=(tB20 if k[0] == "B" else tC20), rel=abs(f["pred20"] - (tB20 if k[0] == "B" else tC20)) / (tB20 if k[0] == "B" else tC20)) for k, f in fits.items()}
        for k in held: held[k]["retained"] = bool(held[k]["rel"] < 0.05)
        out["E254_heldout_N20"] = held; out["n_orbits_20"] = len(m20[0])
        for var in "ABC":
            for t in ([100.0] if var == "A" else [1.0, 10.0]):
                g, _ = ground(m20, var, t); g["N"] = 20; atlas.append(g)
        v["E254a"] = bool(tB20 < 1.25 * tsB[16]); print("held", json.dumps(held), flush=True)
    v["E254c"] = bool(all(abs(tsC[N] - tsB[N]) / tsB[N] < 0.2 for N in tsB))
    out.update(tstar_B=tsB, tstar_C=tsC, verdict=v, runtime_s=time.time() - T0,
               notes="transport: only ⟨−H_hop⟩ (kinetic energy) is reported; no flux-threaded Drude weight was computed in the orbit basis")
    print(json.dumps(v), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E251_254_normalized_geometry.json"), "w"), indent=1, default=float)
