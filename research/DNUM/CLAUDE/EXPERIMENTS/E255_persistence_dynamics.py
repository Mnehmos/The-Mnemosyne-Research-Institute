"""
CLAUDE-DNUM E255 — equilibrium vs dynamical persistence of extensive geometry (CP37; registered in CLAUDE/VALIDATION/
CP37_preregistration.md, commit c64bde0, before this run). Symmetric sector (S_N orbits, E245/E251), variant B
H = −(K0/N) A_sw − t H_hop, K0 = 1, N = 12, 16, t ∈ {0.5, 1, 2} × t*_B(N).
Initial orbit states (registered): CONN = single N-cycle with alternating occupation; SQ = all squares, each 1010 (alternating).
Reported extra (labelled): SQg / CONNg = matter ground state restricted to the all-half-filled-squares / connected subspace.
Diagonal ensemble with exact degenerate-block projection; traces to t = 200 (Δt = 0.5); lifetime = first t with initial-class weight
< 1/2, censored at 200. Gibbs (symmetric sector only — stated limitation) at β ∈ {0.1, 1, 10}.
Mechanism labels: energetic protection (ground state already in the class), kinetic trapping (diagonal-ensemble class weight from the
class start exceeds the ground-state weight by > 0.2), exact conservation (class weight is a constant of motion: [H, Π] = 0 — tested).
 E255a kinetic-trapping verdict at t = t*_B (REPORTED either way).  E255b norm/energy conservation to 1e-10 vs an independent
 Krylov/expm_multiply propagation at t = 50, 200.
Output: DATA/E255_persistence_dynamics.json
"""
import json, os, sys, math, time
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
sys.path.insert(0, os.path.dirname(__file__))
from E245_finite_coupling_half_filling import canon
from E251_254_normalized_geometry import orbit_model_D, ham, tstar, ground
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def classes(order):
    sq = np.array([all(len(b) == 4 for b in st) for st in order]); sq2 = np.array([all(len(b) == 4 and sum(b) == 2 for b in st) for st in order])
    conn = np.array([len(st) == 1 for st in order]); return dict(SQ=sq, SQ2=sq2, CONN=conn)


def restricted_ground(H, mask):
    idx = np.nonzero(mask)[0]; Hs = H[np.ix_(idx, idx)]; ev, V = np.linalg.eigh(Hs); psi = np.zeros(H.shape[0]); psi[idx] = V[:, 0]
    return psi * np.sign(psi.sum())


def analyse(model, t, N):
    order = model[0]; H = ham(model, "B", t).toarray(); ev, V = np.linalg.eigh(H); C = classes(order)
    idx = {st: i for i, st in enumerate(order)}
    starts = {}
    e = np.zeros(len(order)); e[idx[canon([[1, 0] * (N // 2)])]] = 1; starts["CONN"] = (e, "CONN")
    e = np.zeros(len(order)); e[idx[canon([[1, 0, 1, 0]] * (N // 4))]] = 1; starts["SQ"] = (e, "SQ")
    starts["CONNg"] = (restricted_ground(H, C["CONN"]), "CONN"); starts["SQg"] = (restricted_ground(H, C["SQ2"]), "SQ")
    # degenerate blocks
    blocks = []; i = 0
    while i < ev.size:
        j = i + 1
        while j < ev.size and ev[j] - ev[i] < 1e-9: j += 1
        blocks.append((i, j)); i = j
    g = V[:, 0] ** 2; out = dict(t=t, n=len(order), E0=float(ev[0]), gap=float(ev[1] - ev[0]),
                                 ground=dict(P_SQ=float(g[C["SQ"]].sum()), P_CONN=float(g[C["CONN"]].sum())))
    comm = {k: float(np.max(np.abs(H * C[k][None, :] - C[k][:, None] * H))) for k in ("SQ", "CONN")}
    out["commutator_max"] = comm
    times = np.arange(0, 200.0001, 0.5); res = {}
    for name, (psi0, cls) in starts.items():
        c = V.T @ psi0
        diag = {k: 0.0 for k in ("SQ", "CONN")}
        for (a, b) in blocks:
            pb = V[:, a:b] @ c[a:b]
            for k in diag: diag[k] += float(np.sum(pb[C[k]] ** 2))
        ph = np.exp(-1j * np.outer(times, ev)); Psi = (ph * c[None, :]) @ V.T; W = np.abs(Psi) ** 2
        trace = {k: W[:, C[k]].sum(1) for k in ("SQ", "CONN")}
        below = np.nonzero(trace[cls] < 0.5)[0]; life = float(times[below[0]]) if below.size else None
        Hs = sps.csr_matrix(H); chk = []
        for tt in (50.0, 200.0):
            pk = expm_multiply(-1j * Hs * tt, psi0.astype(complex)); pe = Psi[int(tt / 0.5)]
            chk.append(dict(t=tt, diff=float(np.max(np.abs(pk - pe))), norm_dev=float(abs(np.vdot(pk, pk).real - 1)),
                            energy_dev=float(abs(np.vdot(pk, Hs @ pk).real - np.vdot(psi0, Hs @ psi0).real))))
        res[name] = dict(class_=cls, E_initial=float(psi0 @ H @ psi0), diag=diag, lifetime=life, censored=life is None,
                         trace_sample={k: [float(x) for x in trace[k][::40]] for k in trace}, late_mean={k: float(trace[k][200:].mean()) for k in trace},
                         krylov_check=chk)
    out["starts"] = res
    gib = {}
    for beta in (0.1, 1.0, 10.0):
        w = np.exp(-beta * (ev - ev[0])); w /= w.sum(); P = (V ** 2) @ w
        gib[str(beta)] = dict(P_SQ=float(P[C["SQ"]].sum()), P_CONN=float(P[C["CONN"]].sum()), E=float(w @ ev))
    out["gibbs_symmetric_sector"] = gib
    return out


if __name__ == "__main__":
    T0 = time.time(); out = dict(experiment="E255"); v = {}; allres = {}
    for N in (12, 16):
        model = orbit_model_D(N, N // 2); ts = tstar(model, "B"); print("t*_B", N, ts, flush=True)
        allres[str(N)] = dict(tstar_B=ts, runs=[analyse(model, f * ts, N) for f in (0.5, 1.0, 2.0)])
        for r in allres[str(N)]["runs"]:
            print(N, round(r["t"], 4), "ground", r["ground"], {k: (round(x["diag"]["SQ"], 3), round(x["diag"]["CONN"], 3), x["lifetime"]) for k, x in r["starts"].items()}, flush=True)
    trap = {}
    for N, A in allres.items():
        r = A["runs"][1]; trap[N] = dict(SQ=r["starts"]["SQ"]["diag"]["SQ"] - r["ground"]["P_SQ"], SQg=r["starts"]["SQg"]["diag"]["SQ"] - r["ground"]["P_SQ"],
                                         CONN=r["starts"]["CONN"]["diag"]["CONN"] - r["ground"]["P_CONN"], CONNg=r["starts"]["CONNg"]["diag"]["CONN"] - r["ground"]["P_CONN"])
    v["E255a_kinetic_trapping_SQ"] = {N: bool(trap[N]["SQ"] > 0.2) for N in trap}
    v["E255a_kinetic_trapping_CONN"] = {N: bool(trap[N]["CONN"] > 0.2) for N in trap}
    v["E255b"] = bool(all(c["diff"] < 1e-8 and c["norm_dev"] < 1e-10 and c["energy_dev"] < 1e-10 for A in allres.values() for r in A["runs"]
                          for s in r["starts"].values() for c in s["krylov_check"]))
    v["exact_conservation_of_class"] = {N: {k: bool(A["runs"][1]["commutator_max"][k] < 1e-12) for k in ("SQ", "CONN")} for N, A in allres.items()}
    out.update(results=allres, trapping_excess=trap, verdict=v, runtime_s=time.time() - T0)
    print(json.dumps(v), json.dumps(trap), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E255_persistence_dynamics.json"), "w"), indent=1, default=float)
