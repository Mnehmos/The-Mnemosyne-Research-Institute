"""
CLAUDE-DNUM E297 — expansion/contraction cycles re-registered: exact discrete energy, paired statistics, heat-matched static
controls (CP40; registered in CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run).
Apparatus = E290 (prescribed background, NOT self-consistent gravity):
   φ_tt + H(t) φ_t − a^{-2} φ_xx + V'(φ; b²(t)) = 0,  H(t) = H0 sin(2π(t − t_f)/P),  a = exp[(H0 P/2π)(1 − cos 2π(t − t_f)/P)],
   H0 = π ln(a_max)/P.
Changes registered for CP40:
 (1) exact semi-discrete energy E = Σ w a(½v² + V) + Σ(Δs)²/(2 dx a), trapezoid weights w (E188 Neumann Laplacian); rhs
     a Σ w[H(V − ½v²) + ∂_tV] − H Σ(Δs)²/(2 dx a), trapezoid-integrated every step;
 (2) arms STATIC, cyclic (P, a_max) ∈ {(200,1.9), (200,1.3), (100,1.9), (400,1.9)}, heat-matched static controls HM per cyclic arm;
 (3) 16 seeds 6000–6015 × η = ±0.3, paired by (seed, η).
HM: cumulative heating h(t) = E_cyc − E_STATIC at cycle ends (paired run), interpolated linearly, injected every 25 time units as
Gaussian-smoothed (width 1.0) white-noise velocity with exactly solved amplitude; negative increments scale v down.
Phases: 1 = STATIC + cyclic arms; 2 = HM arms (needs phase 1); conv = dt/2 convergence check on 2 runs.
Output: DATA/E297_cycles.json (phase 1 + 2 merged), DATA/E297_convergence.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, VEV, LAM
from E232_radiation_only_removal import dV_deg, TAU, TC, ETA0
from E280_expansion_selection import Vdeg, dVdb2
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TRUN = 800.0; INJ = 25.0
ARMS = [("STATIC", 0, 1.0), ("C200_19", 200, 1.9), ("C200_13", 200, 1.3), ("C100_19", 100, 1.9), ("C400_19", 400, 1.9)]
SEEDS = list(range(6000, 6016))


def run(args):
    arm, P, amax, seed, sgn, heat, dtfac = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx * dtfac
    w = np.full(x.size, dx); w[0] = w[-1] = dx / 2
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    nrng = np.random.default_rng(10_000_000 + 1000 * seed + (sgn > 0))
    k = int(round(3.0 / dx)); ker = np.exp(-0.5 * (np.arange(-k, k + 1) * dx / 1.0)**2); ker /= np.linalg.norm(ker)
    def b2f(t): return VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    def db2(t):
        z = -(t - TC) / TAU
        return VEV**2 * math.exp(z) / TAU if -30 < z < 4 else 0.0
    eta = sgn * ETA0; tf = None; t = 0.0
    H0 = math.pi * math.log(amax) / P if P else 0.0
    def Hf(t): return 0.0 if (tf is None or not P) else H0 * math.sin(2 * math.pi * (t - tf) / P)
    def aof(t): return 1.0 if (tf is None or not P) else math.exp(H0 * P / (2 * math.pi) * (1 - math.cos(2 * math.pi * (t - tf) / P)))
    def fields(s, t):
        # one tanh per step shared by the force, V and ∂V/∂b² (same formulas as E232 dV_deg, E280 Vdeg/dVdb2)
        th = np.tanh(s / VEV); b2 = b2f(t); q = s * s - b2; g = 1 + eta * th**3
        dV = LAM * s * q * g + (LAM / 4) * q * q * eta * 3 * th**2 * (1 - th * th) / VEV
        return lap(s, dx) / aof(t)**2 - dV, (LAM / 4) * q * q * g, -(LAM / 2) * q * g
    acc = lambda s, t: fields(s, t)[0]
    def energy(s, v, t):
        A = aof(t); ds = np.diff(s); return float(np.sum(w * A * (0.5 * v * v + Vdeg(s, b2f(t), eta))) + np.sum(ds * ds) / (2 * dx * A))
    def rhs(s, v, t, Vv=None, dVb=None):
        A = aof(t); Hh = Hf(t); ds = np.diff(s)
        if Vv is None: Vv = Vdeg(s, b2f(t), eta); dVb = dVdb2(s, b2f(t), eta)
        return float(A * np.sum(w * (Hh * (Vv - 0.5 * v * v) + dVb * db2(t))) - Hh * np.sum(ds * ds) / (2 * dx * A))
    a_ = acc(s, t); nstep = 0; rec = []; nxt = None; E25 = []; cyc = []; ncyc = 1; inj = []; nxt_inj = None
    Erun = None; W = 0.0; r_prev = None; resid_max = 0.0; scale = 0.0; E0 = None
    hT = np.array([0.0] + [h[0] for h in heat]) if heat else None; hV = np.array([0.0] + [h[1] for h in heat]) if heat else None
    while True:
        Hc = Hf(t + 0.5 * dt)
        v += 0.5 * dt * a_; v *= math.exp(-0.5 * Hc * dt); s += dt * v; t += dt; a_, Vv, dVb = fields(s, t); v *= math.exp(-0.5 * Hc * dt); v += 0.5 * dt * a_
        nstep = nstep + 1
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf; nxt_inj = tf + INJ; E0 = energy(s, v, t); r_prev = rhs(s, v, t); W = 0.0; E25.append((0.0, E0))
            continue
        if tf is None: continue
        r = rhs(s, v, t, Vv, dVb); W += 0.5 * (r + r_prev) * dt; r_prev = r
        need = (nstep % 10 == 0) or (heat is not None and t >= nxt_inj - 1e-9) or (t - tf >= len(E25) * INJ - 1e-9) or (t - tf >= ncyc * (P if P else 100))
        if not need:
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, aof(t))); nxt += 10.0
            if t >= tf + TRUN + 0.5: break
            continue
        Ecur = energy(s, v, t); res = (Ecur - E0) - W
        # injection (HM arms): energy jump is excluded from the conservation residual by adding it to W
        if heat is not None and t >= nxt_inj - 1e-9:
            tt = nxt_inj - tf; target = float(np.interp(tt, hT, hV)) - float(np.interp(tt - INJ, hT, hV))
            K = 0.5 * float(np.sum(w * v * v))
            if target >= 0:
                xi = np.convolve(nrng.normal(size=x.size), ker, mode="same"); A2 = 0.5 * float(np.sum(w * xi * xi)); B = float(np.sum(w * v * xi))
                al = (-B + math.sqrt(B * B + 4 * A2 * target)) / (2 * A2); v += al * xi
            else:
                v *= math.sqrt(max(1 + target / K, 0.0))
            Enew = energy(s, v, t); got = Enew - Ecur; W += got; inj.append((round(tt, 3), target, got)); Ecur = Enew; nxt_inj += INJ
            res = (Ecur - E0) - W; a_ = acc(s, t)
        resid_max = max(resid_max, abs(res)); scale = max(scale, abs(Ecur - E0))
        if t - tf >= len(E25) * INJ - 1e-9: E25.append((round(t - tf, 3), Ecur))
        if t >= nxt:
            light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
            rec.append((round(t - tf, 3), count_kinks(s, dx), light, aof(t))); nxt += 10.0
        Pc = P if P else 100
        if t - tf >= ncyc * Pc:
            cyc.append(dict(cycle=ncyc, t=t - tf, a=aof(t), E=Ecur, kinks=count_kinks(s, dx))); ncyc += 1
        if t >= tf + TRUN + 0.5: break
    def at(dtt): return min(rec, key=lambda z: abs(z[0] - dtt))
    return dict(arm=arm, P=P, amax=amax, seed=seed, sgn=sgn, dtfac=dtfac, tf=tf, df=at(TRUN)[2] - at(30)[2], kinks_end=rec[-1][1],
                rec=rec[::5], cycles=cyc, E25=E25, inj=inj, cons_resid_max=resid_max, cons_scale=scale, cons_rel=resid_max / max(scale, 1e-12))


def paired(A, B):
    key = lambda r: (r["seed"], r["sgn"]); a = {key(r): r["df"] for r in A}; b = {key(r): r["df"] for r in B}
    d = np.array([a[k] - b[k] for k in sorted(a) if k in b]); se = float(d.std(ddof=1) / math.sqrt(d.size))
    return dict(n=int(d.size), mean=float(d.mean()), se=se, z=float(d.mean() / se) if se > 0 else 0.0, significant=bool(abs(d.mean()) > 2 * se))


if __name__ == "__main__":
    t0 = time.time(); phase = sys.argv[1]; path = os.path.join(ROOT, "DATA", "E297_cycles.json")
    if phase == "1":
        jobs = [(a, P, am, sd, sg, None, 1.0) for (a, P, am) in ARMS for sd in SEEDS for sg in (+1, -1)]
        with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
        json.dump(dict(experiment="E297", phase1_runs=runs, wall_s_phase1=time.time() - t0), open(path, "w"))
        print("phase1 done", time.time() - t0, flush=True)
    if phase == "2":
        out = json.load(open(path)); R = out["phase1_runs"]
        st = {(r["seed"], r["sgn"]): r for r in R if r["arm"] == "STATIC"}; jobs = []
        for (a, P, am) in ARMS[1:]:
            for r in [r for r in R if r["arm"] == a]:
                s0 = dict(st[(r["seed"], r["sgn"])]["E25"])
                heat = [(c["t"], c["E"] - s0[min(s0, key=lambda q: abs(q - c["t"]))]) for c in r["cycles"]]
                jobs.append(("HM_" + a, 0, 1.0, r["seed"], r["sgn"], heat, 1.0))
        with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
        out["phase2_runs"] = runs; out["wall_s_phase2"] = time.time() - t0
        allr = R + runs; S = {}; V = {}
        for (a, P, am) in ARMS:
            for name in ([a] if a == "STATIC" else [a, "HM_" + a]):
                rr = [r for r in allr if r["arm"] == name]
                dfs = np.array([r["df"] for r in rr])
                S[name] = dict(n=len(rr), df=float(dfs.mean()), se=float(dfs.std(ddof=1) / math.sqrt(dfs.size)),
                               cons_rel_max=float(max(r["cons_rel"] for r in rr)), kinks_end=float(np.mean([r["kinks_end"] for r in rr])))
                if name != "STATIC": S[name]["vs_STATIC"] = paired(rr, [r for r in allr if r["arm"] == "STATIC"])
            if a != "STATIC":
                S[a]["vs_HM"] = paired([r for r in allr if r["arm"] == a], [r for r in allr if r["arm"] == "HM_" + a])
                cyc = [r for r in allr if r["arm"] == a]; hm = {(r["seed"], r["sgn"]): r for r in allr if r["arm"] == "HM_" + a}
                stE = {(r["seed"], r["sgn"]): dict(r["E25"]) for r in allr if r["arm"] == "STATIC"}
                heat = []; fid = []
                for j in range(int(TRUN // P)):
                    hj = []; fj = []
                    for r in cyc:
                        c = r["cycles"][j]; s0 = stE[(r["seed"], r["sgn"])]; tq = min(s0, key=lambda q: abs(q - c["t"]))
                        h = c["E"] - s0[tq]; hj.append(h)
                        e_hm = dict(hm[(r["seed"], r["sgn"])]["E25"]); fj.append(e_hm[min(e_hm, key=lambda q: abs(q - c["t"]))] - s0[tq] - h)
                    hj = np.array(hj); heat.append(dict(cycle=j + 1, heating=float(hj.mean()), se=float(hj.std(ddof=1) / math.sqrt(hj.size)),
                                                         hm_minus_target=float(np.mean(fj)), hm_minus_target_rel=float(np.mean(fj) / max(abs(hj.mean()), 1e-12))))
                S[a]["heating"] = heat
                inj = [abs(g - tg) / max(abs(tg), 1e-12) for r in allr if r["arm"] == "HM_" + a for (_, tg, g) in r["inj"] if abs(tg) > 1e-9]
                S[a]["injection_fidelity_max_rel"] = float(max(inj)) if inj else 0.0
        cyc_arms = [a for (a, P, am) in ARMS[1:]]
        V["E297a"] = bool(sum(S[a]["vs_STATIC"]["significant"] for a in cyc_arms) >= 3)
        V["E297b"] = bool(sum(S[a]["vs_HM"]["significant"] and np.sign(S[a]["vs_HM"]["mean"]) == np.sign(S[a]["vs_STATIC"]["mean"])
                              for a in cyc_arms) >= 2)
        V["E297c_all_runs"] = bool(all(r["cons_rel"] < 1e-3 for r in allr)); V["H40_5"] = bool(V["E297a"] and V["E297b"])
        out["summary"] = S; out["verdict"] = V; out["wall_s"] = time.time() - t0
        json.dump(out, open(path, "w"))
        print(json.dumps(V), flush=True)
        for k, v in S.items(): print(k, {q: v[q] for q in v if q not in ("heating",)}, flush=True)
    if phase == "conv":
        jobs = [(a, P, am, 6000, +1, None, f) for (a, P, am) in (("STATIC", 0, 1.0), ("C200_19", 200, 1.9)) for f in (1.0, 0.5)]
        with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
        res = {f"{r['arm']}|{r['dtfac']}": dict(cons_rel=r["cons_rel"], cons_resid_max=r["cons_resid_max"], df=r["df"]) for r in runs}
        ratio = {a: res[f"{a}|1.0"]["cons_resid_max"] / max(res[f"{a}|0.5"]["cons_resid_max"], 1e-300) for a in ("STATIC", "C200_19")}
        out = dict(experiment="E297-convergence", runs=res, ratio=ratio, pass_=bool(all(v >= 3 for v in ratio.values())), wall_s=time.time() - t0)
        json.dump(out, open(os.path.join(ROOT, "DATA", "E297_convergence.json"), "w"), indent=1); print(json.dumps(out), flush=True)
