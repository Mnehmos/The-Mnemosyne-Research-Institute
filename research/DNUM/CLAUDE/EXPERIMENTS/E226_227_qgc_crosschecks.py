"""
CLAUDE-DNUM E226–E227 — QGC CP01–CP08 integration: independent cross-checks (VO16 E216/E218 carry-over; VO17 geometric ecology).
The QGC lineage is kept SEPARATE (handoff README): QGC claims are not added to Claude's originality counts. QGC code was READ,
not executed; every number below is recomputed by an independent implementation.
E226  QGC66–67 'Quantum Graphity' annealing (QGC CP08): degree-only energy E = sum_v (d_v - 2)^2 on N = 12 vertices, initial
      G(N, 0.75), 4000 single-edge-flip Metropolis proposals with T geometric 5 -> 0.02 (reimplemented from the QGC description).
 E226a  theorem: E = 0 iff the graph is 2-regular iff it is a disjoint union of cycles (each of length >= 3).
 E226b  over 100 seeds, the fraction of runs ending in a single connected 12-cycle is < 0.5 (prediction: degree-only energy does
        not select connectivity; the handoff README reports disconnected cycles).
 E226c  QGC's reported final state (diameter 6, mean degree 2.00, d_s = 1.09 at t = 2) is EXACTLY a single 12-cycle:
        diameter 6 and heat-kernel d_s(t = 2) of C_12 recomputed.
 E226d  REPORTED: the 'finite-distance diameter' used by QGC on each outcome (disconnected unions report the largest component's
        diameter), the component-size distribution, and how many runs reach E = 0.
E227  QGC numbers checked against closed forms and Claude data.
 E227a  QGC44 negative-Omega durations 0.71943 / 0.53957 / 0.35971 t_P = 2 t_b = 2/((1+w) sqrt(6 pi rho_c)), rho_c = 0.41 (to 1e-5).
 E227b  QGC44 amplification integrals 0.48194 / 0.36688 / 0.24831 equal Claude E209 G_w (to 1e-5) — two lineages agree.
 E227c  QGC35 M_min = 0.8307 m_P = Claude E194 M_ext = sqrt(8/(9 pi rho_c)) at rho_c = 0.41 (to 1e-4).
 E227d  QGC31 rho_c = 258.98 Mbar^4 = 0.41 (8 pi)^2 (G = 1 -> reduced units), and QGC34's radiation bounce
        a ∝ [1 + (4 rho_c/3) t^2]^{1/4} (kappa = 1 units) equals the G = 1 form [1 + (32 pi/3) rho_c t^2]^{1/4} under
        t_reduced = t / sqrt(8 pi): unit-convention consistency (to 1e-12).
 E227e  QGC60 exp(-100) = 3.7e-44 (to 1 %).
Output: DATA/E226_227_qgc_crosschecks.json
"""
import json, os, math
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def anneal(seed, N=12):
    rng = np.random.default_rng(seed); A = np.zeros((N, N), int)
    for i in range(N):
        for j in range(i + 1, N):
            if rng.random() < 0.75: A[i, j] = A[j, i] = 1
    E = lambda A: int(np.sum((A.sum(1) - 2)**2)); Ec = E(A)
    for T in np.geomspace(5.0, 0.02, 4000):
        i, j = rng.choice(N, size=2, replace=False); A[i, j] = A[j, i] = 1 - A[i, j]; En = E(A); dE = En - Ec
        if dE <= 0 or rng.random() < math.exp(-dE / T): Ec = En
        else: A[i, j] = A[j, i] = 1 - A[i, j]
    return A, Ec


def components(A):
    N = len(A); seen = set(); comps = []
    for s in range(N):
        if s in seen: continue
        stack = [s]; c = []; seen.add(s)
        while stack:
            u = stack.pop(); c.append(u)
            for w in np.nonzero(A[u])[0]:
                if w not in seen: seen.add(int(w)); stack.append(int(w))
        comps.append(sorted(c))
    return comps


def finite_diameter(A):
    N = len(A); D = np.where(A > 0, 1.0, np.inf); np.fill_diagonal(D, 0)
    for k in range(N): D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    f = D[np.isfinite(D)]; return int(f.max())


def ds_t2(A, t=2.0):
    L = np.diag(A.sum(1)) - A.astype(float); ev = np.linalg.eigvalsh(L); w = np.exp(-ev * t)
    return float(2 * t * np.sum(ev * w) / np.sum(w))


if __name__ == "__main__":
    out = dict(experiment="E226_227")
    runs = []
    for sd in range(100):
        A, Ec = anneal(sd); comps = components(A)
        runs.append(dict(seed=sd, E=Ec, n_components=len(comps), sizes=sorted(len(c) for c in comps), two_regular=bool(np.all(A.sum(1) == 2)),
                         single_ring=bool(len(comps) == 1 and np.all(A.sum(1) == 2)), qgc_style_diameter=finite_diameter(A), d_s=ds_t2(A)))
    A11, E11 = anneal(11)
    C12 = np.zeros((12, 12), int)
    for i in range(12): C12[i, (i + 1) % 12] = C12[(i + 1) % 12, i] = 1
    # E226a: every E = 0 outcome is a union of cycles: each component of a 2-regular graph has |E_c| = |V_c|
    a_ok = all(r["two_regular"] == (r["E"] == 0) for r in runs)
    zero = [r for r in runs if r["E"] == 0]
    frac_ring = sum(r["single_ring"] for r in runs) / len(runs)
    out["E226"] = dict(runs=runs, n_E0=len(zero), frac_single_ring=frac_ring, frac_single_ring_among_E0=(sum(r["single_ring"] for r in zero) / max(len(zero), 1)),
                       seed11=dict(E=E11, comps=[len(c) for c in components(A11)], diameter=finite_diameter(A11), d_s=ds_t2(A11), mean_degree=float(A11.sum(1).mean())),
                       C12=dict(diameter=finite_diameter(C12), d_s=ds_t2(C12)),
                       qgc_style_diameter_hist={str(k): sum(1 for r in runs if r["qgc_style_diameter"] == k) for k in range(1, 12)})
    v = dict(E226a=bool(a_ok), E226b=bool(frac_ring < 0.5), E226c=bool(out["E226"]["C12"]["diameter"] == 6 and abs(out["E226"]["C12"]["d_s"] - 1.09) < 0.005), E226d_reported=True)
    print("E226", v, len(zero), frac_ring, out["E226"]["seed11"], out["E226"]["C12"], out["E226"]["qgc_style_diameter_hist"], flush=True)
    # E227
    rc = 0.41
    dur = {w: 2 / ((1 + w) * math.sqrt(6 * math.pi * rc)) for w in (0.0, 1 / 3, 1.0)}
    qd = {0.0: 0.71943, 1 / 3: 0.53957, 1.0: 0.35971}; qI = {"dust": 0.48194, "radiation": 0.36688, "stiff": 0.24831}
    e209 = json.load(open(os.path.join(ROOT, "DATA", "E209_lqc_perturbation_schemes.json")))["E209b"]
    Mext = math.sqrt(8 / (9 * math.pi * rc))
    tt = np.linspace(0, 3, 31)
    aG1 = (1 + (32 * math.pi / 3) * rc * tt**2)**0.25; aK1 = (1 + (4 * rc * (8 * math.pi)**2 / 3) * (tt / math.sqrt(8 * math.pi))**2)**0.25
    out["E227"] = dict(durations=dur, qgc_durations=qd, G_w={k: e209[k]["G_w"] for k in qI}, qgc_I=qI, M_ext_041=Mext, rho_c_reduced=rc * (8 * math.pi)**2,
                       a_units_maxdiff=float(np.max(np.abs(aG1 - aK1))), exp_m100=math.exp(-100))
    v.update(E227a=bool(all(abs(dur[w] - qd[w]) < 1e-5 for w in qd)), E227b=bool(all(abs(e209[k]["G_w"] - qI[k]) < 1e-5 for k in qI)),
             E227c=bool(abs(Mext - 0.8307) < 1e-4), E227d=bool(abs(rc * (8 * math.pi)**2 - 258.98) < 0.01 and out["E227"]["a_units_maxdiff"] < 1e-12),
             E227e=bool(abs(math.exp(-100) / 3.7e-44 - 1) < 0.01))
    out["verdict"] = v; print(json.dumps(v)); print(out["E227"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E226_227_qgc_crosschecks.json"), "w"), indent=1)
