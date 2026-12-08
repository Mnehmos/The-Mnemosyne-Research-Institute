"""
CLAUDE-DNUM E290–E291 — expansion/contraction cycles and environmental selection; energy, entropy proxy, cumulative change
(CP39; registered in CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run). Apparatus = E280 (imported
pieces: lap, count_kinks, dV_deg, quench schedule; E280's Vdeg, dVdb2), prescribed background (NOT self-consistent gravity):
   φ_tt + H(t) φ_t − a^{-2} φ_xx + V'(φ; b²(t)) = 0,  H(t) = H0 sin(2π(t − t_f)/P),  a = exp[(H0 P/2π)(1 − cos 2π(t − t_f)/P)] ≥ 1,
   H0 = π ln(1.9)/P (a_max = 1.9).  Arms STATIC (H ≡ 0), P ∈ {100, 200, 400}; 8 seeds (5000–5007) x η = ±0.3; run to t_f + 800.
 E290a Δf(t_f+30 → t_f+800) per arm; regulation T iff |Δf_P − Δf_STATIC| > 2 SE for ≥ 2 of 3 periods. SE: primary = unpaired
       sqrt(SE_P² + SE_S²) over the 8 seed means (conservative; this choice recorded here before the run); paired SE reported.
 E290b per-cycle Δf_j vs STATIC over the same elapsed window.
 E291a ∫ residual of dE/dt = ∫ a[H(V − ½φ_t² − ½a^{-2}φ_x²) + ∂_tV]dx over t_f → end: < 1 % of max|E(t) − E(t_f)| per run.
 E291b energy at each cycle end (a = 1) minus STATIC energy at the same t (cumulative heating).
 E291c spectral entropy of the normalised |FFT φ_t|² at each cycle end (proxy, not thermodynamic entropy).
 E291d kink count and Δf per cycle.
Output: DATA/E290_291_cycles.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, VEV
from E232_radiation_only_removal import dV_deg, TAU, TC, ETA0, at
from E280_expansion_selection import Vdeg, dVdb2
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TRUN = 800.0


def run(args):
    P, seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    db2 = lambda t: VEV**2 * math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)) / TAU if -(t - TC) / TAU > -30 and -(t - TC) / TAU < 4 else 0.0
    eta = sgn * ETA0; tf = None; t = 0.0
    H0 = math.pi * math.log(1.9) / P if P else 0.0
    def Hf(t): return 0.0 if (tf is None or not P) else H0 * math.sin(2 * math.pi * (t - tf) / P)
    def aof(t): return 1.0 if (tf is None or not P) else math.exp(H0 * P / (2 * math.pi) * (1 - math.cos(2 * math.pi * (t - tf) / P)))
    acc = lambda s, t: lap(s, dx) / aof(t)**2 - dV_deg(s, b2f(t), eta)
    def energy(s, v, t):
        sx = np.gradient(s, dx); A = aof(t); b2 = b2f(t); Hh = Hf(t)
        rho = 0.5 * v * v + 0.5 * sx * sx / A**2 + Vdeg(s, b2, eta)
        rhs = A * (Hh * (Vdeg(s, b2, eta) - 0.5 * v * v - 0.5 * sx * sx / A**2) + dVdb2(s, b2, eta) * db2(t))
        return float(np.sum(A * rho) * dx), float(np.sum(rhs) * dx)
    def spec_entropy(v):
        pw = np.abs(np.fft.rfft(v))**2; pw = pw[1:]; p = pw / pw.sum(); p = p[p > 0]; return float(-(p * np.log(p)).sum() / math.log(len(pw)))
    a_ = acc(s, t); rec = []; nxt = None; Eacc = None; Etr = []; cyc = []; ncyc = 1
    while True:
        Hc = Hf(t + 0.5 * dt)
        v += 0.5 * dt * a_; v *= math.exp(-0.5 * Hc * dt); s += dt * v; t += dt; a_ = acc(s, t); v *= math.exp(-0.5 * Hc * dt); v += 0.5 * dt * a_
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf; E0, r0 = energy(s, v, t); Eacc = [t, E0, 0.0, r0]; Etr.append((0.0, E0, 0.0))
        if tf is not None:
            if int(round((t - tf) / dt)) % 20 == 0:
                E1, r1 = energy(s, v, t); Eacc[2] += 0.5 * (Eacc[3] + r1) * (t - Eacc[0]); Eacc[0], Eacc[3] = t, r1
                Etr.append((t - tf, E1, Eacc[2]))
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, aof(t))); nxt += 10.0
            Pc = P if P else 200
            if t - tf >= ncyc * Pc:
                E1, _ = energy(s, v, t); light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                cyc.append(dict(cycle=ncyc, t=t - tf, a=aof(t), E=E1, kinks=count_kinks(s, dx), light=light, S_spec=spec_entropy(v)))
                ncyc += 1
            if t >= tf + TRUN + 0.5: break
    Etr = np.array(Etr); res = (Etr[:, 1] - Etr[0, 1]) - Etr[:, 2]; scale = float(np.max(np.abs(Etr[:, 1] - Etr[0, 1])))
    return dict(P=P, seed=seed, sgn=sgn, tf=tf, rec=rec, cycles=cyc, cons_resid_max=float(np.max(np.abs(res))), cons_scale=scale,
                cons_rel=float(np.max(np.abs(res)) / max(scale, 1e-12)), E_traj=Etr[::25].tolist())


def seedmeans(R, f):
    return np.array([np.mean([f(r) for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(P, 5000 + sd, sg) for P in (0, 100, 200, 400) for sd in range(8) for sg in (+1, -1)]
    with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
    S = {}; df = lambda r, t1, t2: at(r["rec"], t2)[2] - at(r["rec"], t1)[2]
    base = seedmeans([r for r in runs if r["P"] == 0], lambda r: df(r, 30, TRUN))
    for P in (0, 100, 200, 400):
        R = [r for r in runs if r["P"] == P]; m = seedmeans(R, lambda r: df(r, 30, TRUN))
        Pc = P if P else 200; ncy = int(TRUN // Pc)
        percyc = [seedmeans(R, lambda r, j=j: df(r, j * Pc if j else 30, (j + 1) * Pc)).mean() for j in range(ncy)]
        stat_same = [seedmeans([r for r in runs if r["P"] == 0], lambda r, j=j: df(r, j * Pc if j else 30, (j + 1) * Pc)).mean() for j in range(ncy)]
        cyc_E = []
        for j in range(ncy):
            ej = [c["E"] for r in R for c in r["cycles"] if c["cycle"] == j + 1]
            es = [min(r0["E_traj"], key=lambda z: abs(z[0] - (j + 1) * Pc))[1] for r0 in runs if r0["P"] == 0]
            Sj = [c["S_spec"] for r in R for c in r["cycles"] if c["cycle"] == j + 1]
            kj = [c["kinks"] for r in R for c in r["cycles"] if c["cycle"] == j + 1]
            cyc_E.append(dict(cycle=j + 1, E_mean=float(np.mean(ej)), E_static_mean=float(np.mean(es)), heating=float(np.mean(ej) - np.mean(es)),
                              S_spec=float(np.mean(Sj)), kinks=float(np.mean(kj))))
        d = m - base
        S[str(P)] = dict(df=float(m.mean()), se=float(m.std(ddof=1) / math.sqrt(m.size)), per_cycle_df=[float(x) for x in percyc],
                         static_same_windows=[float(x) for x in stat_same], cycle_end=cyc_E,
                         diff_vs_static=float(d.mean()), se_paired=float(d.std(ddof=1) / math.sqrt(d.size)) if P else 0.0,
                         cons_rel_max=float(max(r["cons_rel"] for r in R)), kinks_end=float(np.mean([r["rec"][-1][1] for r in R])))
        print(P, {k: v for k, v in S[str(P)].items() if k != "cycle_end"}, flush=True)
    se0 = S["0"]["se"]; reg = {}
    for P in (100, 200, 400):
        se_u = math.sqrt(S[str(P)]["se"]**2 + se0**2); diff = S[str(P)]["df"] - S["0"]["df"]
        reg[str(P)] = dict(diff=diff, se_unpaired=se_u, z_unpaired=diff / se_u, z_paired=diff / max(S[str(P)]["se_paired"], 1e-15),
                           significant=bool(abs(diff) > 2 * se_u))
    v = dict(E290a_regulation=bool(sum(r["significant"] for r in reg.values()) >= 2), regulation=reg,
             E291a=bool(all(S[k]["cons_rel_max"] < 0.01 for k in S)))
    print(json.dumps(v), flush=True)
    out = dict(experiment="E290-E291", summary=S, verdict=v, runs=runs, wall_s=time.time() - t0)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E290_291_cycles.json"), "w"), indent=1)
