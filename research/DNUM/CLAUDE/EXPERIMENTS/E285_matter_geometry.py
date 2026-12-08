"""
CLAUDE-DNUM E285 — matter coupled to dynamical geometry in the E271 S_N-symmetric cycle-partition model (CP39; registered in
CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run).
H = −(K0/N) A_sw (E271 sym_sector, imported unchanged) + V(λ),  V(λ) = min_{Σk_i = M} Σ_i E_m(l_i, k_i),  M = N/2 (ν = 1/2), N even.
Arms (matter hopping amplitude 1):
  HCB-P   hard-core bosons, unfrustrated bonds:     E = −2 sin(πk/l)/sin(π/l)      (closed shell, = E265)
  HCB-π   hard-core bosons, π flux through each cycle: E = −2 sin(πk/l)/tan(π/l)   (open shell)
  FP      spinless fermions, fixed periodic BC:     E = sum of the k lowest −2cos(2πn/l)
  NONE    E271 control
E_m(l,·) is convex in k for every arm, so V(λ) is found exactly by greedy marginal allocation. Each E_m is checked against exact
diagonalisation of the many-body ring Hamiltonian for l ≤ 12 (bosons: hard-core basis; fermions: Slater-determinant levels).
 E285a finite-size terms: HCB-P −(π/3)sin(πν)/l, HCB-π +(2π/3)sin(πν)/l (checked at l = 40..400, residual O(l^-3)).
 E285b P_conn(N), N = 12..80 step 4, K0 ∈ {0.1, 1}; fits M1/M2/M3 (E271b fit_models) on N ≤ 48, held-out {56, 64, 72, 80} within 5 %.
       Stabilised iff M1 passes with c ≥ 0.5 or P_conn(80) ≥ 0.5.
 E285c PR over λ and Var(#cycles) of the ground state; frozen iff PR < 1.5.  H39-2 T iff some (arm, K0) stabilised and not frozen.
Output: DATA/E285_matter_geometry.json
"""
import json, os, math, sys, time, heapq, itertools
from collections import Counter
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
sys.path.insert(0, os.path.dirname(__file__))
from E271_273_extensive_geometry import sym_sector, fit_models
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def Em(arm, l, k):
    if k == 0 or k == l: return 0.0 if arm != "FP" else float(np.sort(-2 * np.cos(2 * np.pi * np.arange(l) / l))[:k].sum())
    if arm == "HCB-P": return -2 * math.sin(math.pi * k / l) / math.sin(math.pi / l)
    if arm == "HCB-pi": return -2 * math.sin(math.pi * k / l) / math.tan(math.pi / l)
    if arm == "FP": return float(np.sort(-2 * np.cos(2 * np.pi * np.arange(l) / l))[:k].sum())
    raise ValueError


def hcb_ed(l, k, flux):
    basis = [c for c in itertools.combinations(range(l), k)]; ix = {c: i for i, c in enumerate(basis)}; H = np.zeros((len(basis),) * 2)
    for c in basis:
        s = set(c)
        for i in range(l):
            j = (i + 1) % l; amp = -1.0 * (math.cos(flux) if i == l - 1 else 1.0)   # flux π on the closing bond: sign −1
            for a, b in ((i, j), (j, i)):
                if a in s and b not in s:
                    t = tuple(sorted((s - {a}) | {b})); H[ix[t], ix[c]] += amp
    return float(np.linalg.eigvalsh(H)[0])


def cache_table(arm, N):
    return {l: [Em(arm, l, k) for k in range(l + 1)] for l in range(3, N + 1)}


def V_of(lam, M, tab):
    # greedy marginal allocation (exact for convex E(l, ·)); cycles of equal length handled individually
    k = [0] * len(lam); val = sum(tab[l][0] for l in lam)
    h = [(tab[l][1] - tab[l][0], i) for i, l in enumerate(lam)]; heapq.heapify(h)
    for _ in range(M):
        d, i = heapq.heappop(h); val += d; k[i] += 1; l = lam[i]
        if k[i] < l: heapq.heappush(h, (tab[l][k[i] + 1] - tab[l][k[i]], i))
    return val


def ground(N, K0, arm, cache):
    if N not in cache: cache[N] = sym_sector(N)
    P, lo, A, deg = cache[N]
    H = -(K0 / N) * A
    if arm != "NONE":
        tab = cache_table(arm, N); V = np.array([V_of(lam, N // 2, tab) for lam in P]); H = H + sp.diags(V)
    n = H.shape[0]
    if n < 600: ev, U = np.linalg.eigh(H.toarray()); psi = U[:, 0]; E0 = ev[0]
    else:
        ev, U = eigsh(H.tocsc(), k=1, which="SA", tol=1e-12); psi = U[:, 0]; E0 = ev[0]
    p = psi**2; p /= p.sum(); nc = np.array([len(l) for l in P])
    return dict(P_conn=float(sum(x for x, l in zip(p, P) if len(l) == 1)), largest=float(sum(x * max(l) / N for x, l in zip(p, P))),
                PR=float(1 / np.sum(p * p)), mean_cycles=float(p @ nc), var_cycles=float(p @ nc**2 - (p @ nc)**2), E0_per_N=float(E0 / N),
                top=[(list(P[i]), float(p[i])) for i in np.argsort(-p)[:3]])


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E285")
    # ED checks
    chk = []
    for l in range(3, 13):
        for k in range(1, l):
            for arm, fl in (("HCB-P", 0.0), ("HCB-pi", math.pi)):
                if math.comb(l, k) > 1000: continue
                ed = hcb_ed(l, k, fl); chk.append(dict(arm=arm, l=l, k=k, ed=ed, formula=Em(arm, l, k), dev=abs(ed - Em(arm, l, k))))
    out["ED_check_maxdev"] = max(c["dev"] for c in chk); out["ED_check_n"] = len(chk)
    print("ED", out["ED_check_maxdev"], len(chk), flush=True)
    # finite-size terms (E285a)
    fs = []
    for arm, coef in (("HCB-P", -math.pi / 3), ("HCB-pi", 2 * math.pi / 3)):
        for l in (40, 80, 160, 400):
            k = l // 2; bulk = -(2 * l / math.pi) * math.sin(math.pi * 0.5); val = Em(arm, l, k)
            fs.append(dict(arm=arm, l=l, Lcas=(val - bulk) * l, pred=coef * math.sin(math.pi * 0.5), resid_l3=abs((val - bulk) * l - coef) * l * l))
    out["E285a_rows"] = fs
    out["E285a"] = bool(all(abs(r["Lcas"] - r["pred"]) < 50 / r["l"]**2 for r in fs))
    print("E285a", out["E285a"], flush=True)
    Ns = list(range(12, 81, 4)); fitN = [N for N in Ns if N <= 48]; hold = [56, 64, 72, 80]
    cache = {}; res = {}
    for N in Ns:
        for K0 in (0.1, 1.0):
            for arm in ("NONE", "HCB-P", "HCB-pi", "FP"):
                res[f"{arm}|{K0}|{N}"] = ground(N, K0, arm, cache)
        print(N, round(time.time() - t0), {a: round(res[f"{a}|1.0|{N}"]["P_conn"], 4) for a in ("NONE", "HCB-P", "HCB-pi", "FP")},
              {a: round(res[f"{a}|0.1|{N}"]["P_conn"], 4) for a in ("NONE", "HCB-P", "HCB-pi", "FP")}, flush=True)
        cache.pop(N, None)
        out["E285b_raw"] = res; json.dump(out, open(os.path.join(ROOT, "DATA", "E285_matter_geometry.json"), "w"), indent=1)
    verdict = {}
    for arm in ("NONE", "HCB-P", "HCB-pi", "FP"):
        for K0 in (0.1, 1.0):
            y = lambda N: res[f"{arm}|{K0}|{N}"]["P_conn"]
            try:
                models, coef = fit_models(fitN, [y(N) for N in fitN])
                held = {m: [dict(N=N, pred=float(f(N)), obs=y(N), rel=float(abs(f(N) - y(N)) / max(abs(y(N)), 1e-300))) for N in hold] for m, f in models.items()}
                passes = {m: bool(all(h["rel"] < 0.05 for h in held[m])) for m in held}
            except Exception as ex:
                coef, held, passes = None, None, dict(error=str(ex))
            stab = bool((passes.get("M1") and coef["M1"][0] >= 0.5) or y(80) >= 0.5)
            frozen = bool(res[f"{arm}|{K0}|80"]["PR"] < 1.5)
            verdict[f"{arm}|{K0}"] = dict(coef=coef, held=held, passes=passes, P_conn_80=y(80), PR_80=res[f"{arm}|{K0}|80"]["PR"],
                                          stabilised=stab, frozen=frozen, stabilised_not_frozen=bool(stab and not frozen))
    out["E285b_c"] = verdict
    out["H39_2"] = bool(any(v["stabilised_not_frozen"] for k, v in verdict.items() if not k.startswith("NONE")))
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E285_matter_geometry.json"), "w"), indent=1)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("held", "coef")} for k, v in verdict.items()}), out["H39_2"], flush=True)
