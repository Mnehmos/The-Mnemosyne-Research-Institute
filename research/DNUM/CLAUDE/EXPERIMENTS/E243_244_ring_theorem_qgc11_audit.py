"""
CLAUDE-DNUM E243–E244 (CP36; registered in CLAUDE/VALIDATION/CP36_preregistration.md, commit b753256, before this run).
Independent reconstruction: the principal's 39 Hamiltonians, N ≤ 100 optimisation code and the QGC CP11 package did NOT arrive.
E243  ring formula E(N,m) = −2 sin(πm/N)/sin(π/N) (hard-core bosons, t = 1), fixed-m and half-filling fragmentation, bound proof.
E244  QGC11 component-reward audit by reconstruction (N = 6, labeled multiplicities, ground-state Boltzmann weights).
Output: DATA/E243_244_ring_theorem_qgc11_audit.json
"""
import json, os, math, itertools
import numpy as np
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
INF = float("inf")


def ring_ed(N, m, stats="boson"):
    if m == 0: return 0.0
    occs = list(itertools.combinations(range(N), m)); oi = {o: i for i, o in enumerate(occs)}
    r, c, d = [], [], []
    for o in occs:
        so = set(o)
        for i in range(N):
            j = (i + 1) % N
            for src, dst in ((i, j), (j, i)):
                if src in so and dst not in so:
                    new = tuple(sorted((so - {src}) | {dst})); sg = 1.0
                    if stats == "fermion":
                        lo, hi = min(src, dst), max(src, dst); sg = (-1.0)**sum(1 for q in so if lo < q < hi)
                    r.append(oi[new]); c.append(oi[o]); d.append(-sg)
    H = sps.csr_matrix((d, (r, c)), shape=(len(occs), len(occs)))
    if H.shape[0] <= 1500: return float(np.linalg.eigvalsh(H.toarray())[0])
    return float(eigsh(H, k=1, which="SA", tol=1e-13)[0][0])


def E_b(l, m): return 0.0 if m in (0, l) else -2 * math.sin(math.pi * m / l) / math.sin(math.pi / l)
def E_f(l, m):   # spinless fermions, periodic ring (Jordan–Wigner on a cycle with the E238 sign convention): m lowest of −2cos(2πk/l)
    return float(np.sort(-2 * np.cos(2 * np.pi * np.arange(l) / l))[:m].sum()) if m else 0.0


def dp(Nmax, Efun):
    """best[n][m] = min over disjoint-cycle partitions (parts ≥ 3) of n vertices and allocations of m particles."""
    best = np.full((Nmax + 1, Nmax + 1), INF); best[0, 0] = 0.0
    tab = {l: np.array([Efun(l, j) for j in range(l + 1)]) for l in range(3, Nmax + 1)}
    for n in range(3, Nmax + 1):
        for l in range(3, n + 1):
            prev = best[n - l]
            for j in range(l + 1):
                cand = np.full(Nmax + 1, INF); cand[j:] = prev[:Nmax + 1 - j] + tab[l][j]
                best[n] = np.minimum(best[n], cand)
    return best


def optimal_partition(N, m, Efun, best):
    """one minimising partition (greedy back-track)"""
    parts = []; n, mm = N, m
    while n > 0:
        found = False
        for l in range(3, n + 1):
            for j in range(min(l, mm) + 1):
                if abs(best[n - l, mm - j] + Efun(l, j) - best[n, mm]) < 1e-9:
                    parts.append((l, j)); n -= l; mm -= j; found = True; break
            if found: break
    return sorted(parts, reverse=True)


out = dict(experiment="E243_244", note="principal handoff package not received; independent reconstruction"); v = {}
# ---- E243a
errs = []; ferm = []
for N in range(3, 17):
    for m in range(0, N + 1):
        e = ring_ed(N, m); errs.append(dict(N=N, m=m, ed=e, formula=E_b(N, m), err=abs(e - E_b(N, m))))
        if N <= 12 and 0 < m < N:
            ef = ring_ed(N, m, "fermion"); ferm.append(dict(N=N, m=m, ed=ef, formula=E_f(N, m), err=abs(ef - E_f(N, m))))
maxerr = max(r["err"] for r in errs)
v["E243a"] = bool(maxerr < 1e-10)
out["E243a"] = dict(n_hamiltonians=len(errs), max_abs_err=maxerr, fermion_check_max_err=max(r["err"] for r in ferm),
                    n_fermion_hamiltonians=len(ferm))
print("E243a", len(errs), maxerr, max(r["err"] for r in ferm), flush=True)
# ---- E243b/c DP
NM = 100
B = dp(NM, E_b)
m2 = [dict(N=N, best=float(B[N, 2]), conn=E_b(N, 2), dE=float(E_b(N, 2) - B[N, 2]), formula=4 * (1 - math.cos(math.pi / N)))
      for N in range(6, NM + 1)]
v["E243b"] = bool(all(abs(r["best"] + 4) < 1e-12 and abs(r["dE"] - r["formula"]) < 1e-12 for r in m2)
                  and abs(NM**2 * m2[-1]["dE"] - 2 * math.pi**2) < 0.01)
half = []
for N in range(6, NM + 1, 2):
    half.append(dict(N=N, conn=E_b(N, N // 2), best=float(B[N, N // 2]), squares=(-2 * math.sqrt(2) * N / 4 if N % 4 == 0 else None),
                     partition=optimal_partition(N, N // 2, E_b, B), global_best_any_m=float(B[N].min())))
tbl = {8: (-5.226, -5.657), 20: (-12.785, -14.142), 40: (-25.491, -28.284), 100: (-63.672, -70.711)}
hc = {r["N"]: r for r in half}
v["E243c"] = bool(all(abs(hc[N]["best"] - hc[N]["squares"]) < 1e-9 and all(p == (4, 2) for p in hc[N]["partition"])
                      for N in range(8, NM + 1, 4))
                  and all(abs(round(hc[N]["conn"], 3) - a) < 1e-9 and abs(round(hc[N]["best"], 3) - b) < 1e-9 for N, (a, b) in tbl.items()))
# ---- E243d bound −E(l,m) ≤ l/√2, equality only (4,2)
worst = []; viol = []
for l in range(3, 10001):
    ms = [(l - 1) // 2, (l + 1) // 2] if l % 2 else [l // 2]
    for m in set(ms):
        g = -E_b(l, m) - l / math.sqrt(2)
        worst.append((l, m, g))
        if g > 1e-12 or (abs(g) <= 1e-12 and (l, m) != (4, 2)): viol.append((l, m, g))
# max over m is at m nearest l/2 (sin(πm/l) unimodal) — checked exhaustively for l ≤ 200
exh = all(max(-E_b(l, m) for m in range(l + 1)) == max(-E_b(l, m) for m in ([(l - 1) // 2, (l + 1) // 2] if l % 2 else [l // 2]))
          for l in range(3, 201))
margins = sorted(worst, key=lambda z: -z[2])[:4]
v["E243d"] = bool(not viol and exh)
out["E243d"] = dict(violations=viol[:5], top_margins=margins, max_over_m_at_half_exhaustive_l_le_200=exh,
                    proof="−E(l,m) ≤ max_m 2 sin(πm/l)/sin(π/l): even l: 2/sin(π/l); odd l: 1/sin(π/2l). sin x ≥ x(1 − x²/6). "
                          "Odd l ≥ 5: 1/sin(π/2l) ≤ 2l/(π·0.9836) = 0.647 l < 0.7071 l. Even l ≥ 6: 2/sin(π/l) ≤ 2l/(π·0.9543) = 0.667 l < 0.7071 l. "
                          "l = 3: 2 < 2.121; l = 4: m = 2 gives 2√2 = 4/√2 (equality), m = 1, 3 give 2. Summing over components: "
                          "E ≥ −N/√2 for every 2-regular simple graph and EVERY particle number, equality iff all components are squares with 2 bosons.")
# ---- E243e fermions
F = dp(NM, E_f)
fh = [dict(N=N, best=float(F[N, N // 2]), partition=optimal_partition(N, N // 2, E_f, F), conn=E_f(N, N // 2),
           boson_best=float(B[N, N // 2])) for N in range(8, 41, 2)]
fermion_squares_optimal = any(all(p == (4, 2) for p in r["partition"]) for r in fh)
v["E243e_squares_not_optimal_for_fermions"] = bool(not fermion_squares_optimal)
out["E243bc"] = dict(m2=m2[::7] + [m2[-1]], N2dE_at_100=NM**2 * m2[-1]["dE"], half=half, fermion_half=fh)
# fermion per-vertex optimum
pv = sorted(((E_f(l, m) / l, l, m) for l in range(3, 61) for m in range(l + 1)))[:5]
out["E243e"] = dict(fermion_best_per_vertex=pv, boson_best_per_vertex=sorted(((E_b(l, m) / l, l, m) for l in range(3, 61) for m in range(l + 1)))[:3])
print("E243", {k: v[k] for k in v}, flush=True)
print("fermion half", [(r["N"], r["best"], r["partition"]) for r in fh[:6]], pv, flush=True)

# ---- E244 QGC11 reconstruction
w = {"conn": 60, "frag": 10}       # labeled 2-regular graphs on 6 vertices: C6 (60), 2xC3 (10)
def egs(kind, m):
    if kind == "conn": return E_b(6, m)
    return min(E_b(3, j) + E_b(3, m - j) for j in range(0, m + 1) if j <= 3 and m - j <= 3)
def P(m, beta, eps, wts=w):
    z = {k: wts[k] * math.exp(-beta * (egs(k, m) + eps * (1 if k == "conn" else 2))) for k in wts}
    return z["frag"] / sum(z.values())
# fit beta from m=2 unbiased = 0.9725 (rounded value; solve exactly then report)
from scipy.optimize import brentq
beta = brentq(lambda b: P(2, b, 0.0) - 0.9725, 0.01, 100)
eps = brentq(lambda e: P(1, beta, e) - 0.6539, -5, 0.0)
pred = {f"m{m}_{'biased' if bi else 'unbiased'}": P(m, beta, eps if bi else 0.0) for m in (1, 2, 3) for bi in (True, False)}
target = dict(m1_biased=0.6539, m2_biased=0.9975, m3_biased=0.6539, m1_unbiased=0.1429, m2_unbiased=0.9725, m3_unbiased=0.1429)
dev = {k: pred[k] - target[k] for k in target}
v["E244a"] = bool(all(abs(d) < 0.0001 + 1e-12 for d in dev.values()))
# sensitivity
sens = dict(
    unlabeled_measure={f"m{m}": P(m, beta, 0.0, {"conn": 1, "frag": 1}) for m in (1, 2, 3)},
    beta_scan={str(b): {f"m{m}": P(m, b, 0.0) for m in (1, 2, 3)} for b in (1, 3, 10, 30)},
    exact_ground_energies={f"m{m}": dict(conn=egs("conn", m), frag=egs("frag", m)) for m in (1, 2, 3)})
# full-spectrum (finite-beta trace) variant
def spec(kind, m):
    if kind == "conn":
        occ = list(itertools.combinations(range(6), m)); edges = [(i, (i + 1) % 6) for i in range(6)]
    else:
        occ = list(itertools.combinations(range(6), m)); edges = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)]
    oi = {o: i for i, o in enumerate(occ)}; H = np.zeros((len(occ), len(occ)))
    for o in occ:
        so = set(o)
        for (i, j) in edges:
            for a_, b_ in ((i, j), (j, i)):
                if a_ in so and b_ not in so: H[oi[tuple(sorted((so - {a_}) | {b_}))], oi[o]] -= 1
    return np.linalg.eigvalsh(H)
def Ptrace(m, b, e):
    z = {k: w[k] * np.sum(np.exp(-b * (spec(k, m) + e * (1 if k == "conn" else 2)))) for k in w}
    return float(z["frag"] / sum(z.values()))
sens["full_trace_same_beta_eps"] = {f"m{m}_{'biased' if bi else 'unbiased'}": Ptrace(m, beta, eps if bi else 0.0) for m in (1, 2, 3) for bi in (True, False)}
out["E244"] = dict(beta=beta, eps_component=eps, predictions=pred, targets=target, deviations=dev, sensitivity=sens,
                   not_addressed="QGC11 99.08 % (vacuum configuration unspecified in PRS23; package not received)")
print("E244", beta, eps, json.dumps(pred), flush=True)
out["verdict"] = v; print(json.dumps(v))
json.dump(out, open(os.path.join(ROOT, "DATA", "E243_244_ring_theorem_qgc11_audit.json"), "w"), indent=1, default=float)
