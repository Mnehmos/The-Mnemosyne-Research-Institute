"""
CLAUDE-DNUM E280 — coupled expansion and environmental selection (CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md,
commit 587b012, before this run). E232 RICH ensemble (degenerate DNUM potential, η = ±0.3, quench τ = 32, seeds 5000–5007 x ±),
with de Sitter-like expansion a(t) = exp(H (t − t_f)) switched on at domain formation t_f, 1+1 FRW comoving field equation
  φ_tt + H φ_t − a^{-2} φ_xx + V'(φ; b²(t)) = 0        (from S = ∫ a [½φ_t² − ½a^{-2}φ_x² − V] dt dx).
Comoving-box energy E = ∫ a ρ dx, ρ = ½φ_t² + ½a^{-2}φ_x² + V obeys dE/dt = ∫ a [H (V − ½φ_t² − ½a^{-2}φ_x²) + ∂_t V] dx,
checked to 1 % (registered "conservation").
DEVIATION (recorded before the run, resolution): the comoving kink width shrinks as 1/a; with dx = 0.1 the run is stopped when
a = 2 (≥ 3.5 cells per kink width), i.e. t_end − t_f = min(400.5, ln 2 / H). The registered window t_f+30 → t_f+400 is therefore
executable for H ∈ {0, 0.001}; for all H the common window t_f+30 → t_f+30+ln2/0.01 (= +99.3) is compared (labelled post hoc).
No thermal pressure enters any junction condition (none is used).
Output: DATA/E280_expansion_selection.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, VEV
from E232_radiation_only_removal import dV_deg, TAU, TC, ETA0, at
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WIN = math.log(2) / 0.01


def Vdeg(s, b2, eta):
    th = np.tanh(s / VEV); return (LAM / 4) * (s * s - b2)**2 * (1 + eta * th**3)


def dVdb2(s, b2, eta):
    th = np.tanh(s / VEV); return -(LAM / 2) * (s * s - b2) * (1 + eta * th**3)


def run(args):
    Hh, seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    db2 = lambda t: VEV**2 * math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)) / TAU if -(t - TC) / TAU > -30 and -(t - TC) / TAU < 4 else 0.0
    eta = sgn * ETA0; tf = None; t = 0.0; rec = []; nxt = None
    aof = lambda t: 1.0 if tf is None else math.exp(Hh * (t - tf))
    acc = lambda s, t: lap(s, dx) / aof(t)**2 - dV_deg(s, b2f(t), eta)
    a_ = acc(s, t); tend = None; Ecal = []
    def energy(s, v, t):
        sx = np.gradient(s, dx); A = aof(t); b2 = b2f(t)
        rho = 0.5 * v * v + 0.5 * sx * sx / A**2 + Vdeg(s, b2, eta)
        rhs = A * (Hh * (Vdeg(s, b2, eta) - 0.5 * v * v - 0.5 * sx * sx / A**2) + dVdb2(s, b2, eta) * db2(t))
        return float(np.sum(A * rho) * dx), float(np.sum(rhs) * dx)
    Eacc = None
    while True:
        Hcur = 0.0 if tf is None else Hh
        # leapfrog with friction split symmetrically (exact exponential damping of v over half steps)
        v += 0.5 * dt * a_; v *= math.exp(-0.5 * Hcur * dt); s += dt * v; t += dt; a_ = acc(s, t); v *= math.exp(-0.5 * Hcur * dt); v += 0.5 * dt * a_
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf; tend = tf + min(400.5, (math.log(2) / Hh) if Hh > 0 else 1e9)
            E0, r0 = energy(s, v, t); Eacc = [t, E0, 0.0, r0]
        if tf is not None:
            if t - tf >= 30 and t - tf <= 130 and int(round((t - tf) / dt)) % 40 == 0:
                E1, r1 = energy(s, v, t); Eacc[2] += 0.5 * (Eacc[3] + r1) * (t - Eacc[0]); Eacc[0], Eacc[3] = t, r1
                Ecal.append((t - tf, E1, Eacc[2]))
            elif t - tf < 30 and int(round((t - tf) / dt)) % 40 == 0:
                E1, r1 = energy(s, v, t); Eacc[2] += 0.5 * (Eacc[3] + r1) * (t - Eacc[0]); Eacc[0], Eacc[3] = t, r1
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, aof(t))); nxt += 10.0
            if t >= tend or t >= tf + 400.5: break
    # conservation: compare E(t) − E(t_f+30) against the integrated rhs over the same interval
    if len(Ecal) > 2:
        dE = Ecal[-1][1] - Ecal[0][1]; dI = Ecal[-1][2] - Ecal[0][2]; cons = abs(dE - dI) / max(abs(dE), 1e-12) if abs(dE) > 1e-9 else abs(dE - dI)
    else:
        dE = dI = cons = None
    return dict(H=Hh, seed=seed, sgn=sgn, rec=rec, t_end_minus_tf=tend - tf, cons_rel=cons, dE=dE, dE_pred=dI)


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(H, 5000 + sd, sg) for H in (0.0, 0.001, 0.003, 0.01) for sd in range(8) for sg in (+1, -1)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        runs = p.map(run, jobs, chunksize=1)
    S = {}
    for H in (0.0, 0.001, 0.003, 0.01):
        R = [r for r in runs if r["H"] == H]
        def dstat(t1, t2):
            pm = np.array([np.mean([at(r["rec"], t2)[2] - at(r["rec"], t1)[2] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])
            return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(pm.size))
        tmax = min(r["t_end_minus_tf"] for r in R)
        S[str(H)] = dict(delta_common=dstat(30, 30 + WIN), delta_full=dstat(30, min(400, tmax - 1)), t_end=tmax,
                         kinks_end=float(np.mean([r["rec"][-1][1] for r in R])), a_end=float(np.mean([r["rec"][-1][3] for r in R])),
                         cons_rel_max=float(max(r["cons_rel"] for r in R if r["cons_rel"] is not None)))
        print(H, S[str(H)], flush=True)
    dc = [S[str(H)]["delta_common"][0] for H in (0.0, 0.001, 0.003, 0.01)]
    v = dict(conservation=bool(all(S[k]["cons_rel_max"] < 0.01 for k in S)),
             E280_monotone_common=bool(all(dc[i + 1] <= dc[i] + 1e-12 for i in range(3))),
             E280_half_common=bool(dc[3] < 0.5 * dc[0]),
             registered_window_executable_for=[H for H in (0.0, 0.001, 0.003, 0.01) if S[str(H)]["t_end"] >= 400])
    out = dict(experiment="E280", summary=S, verdict=v, runs=runs, window_common=WIN, wall_s=time.time() - t0)
    print(json.dumps(v), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E280_expansion_selection.json"), "w"), indent=1)
