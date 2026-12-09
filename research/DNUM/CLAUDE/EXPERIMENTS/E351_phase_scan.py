"""CLAUDE-DNUM E351 (CP44 Track B; registered in CLAUDE/VALIDATION/CP44_preregistration.md before any run). Derived from
E344_friction_work.py by adding mode "friction_phase": a ≡ 1, H = AMP·H0·sin(2π(t−t_f)/P + PHI) (args[9] = PHI, args[10] = AMP).
Usage: python3 E351_phase_scan.py {check|E351}
Original E344 docstring follows.
CLAUDE-DNUM E344–E345 (CP43 Track B; registered in CLAUDE/VALIDATION/CP43_preregistration.md before any run).
run() = E329's run() with diagnostic accumulators W_H = −∫HΣwv²dt, K_int = ∫Σwv²dt, W_V (∂_tV part), W_geo = W − W_V
(trapezoid in t, like W; dynamics untouched — checked by E344-0), plus modes friction_neg (H → −H, a ≡ 1) and
friction_const (H ≡ γ0 after t_f, a ≡ 1). Usage: python3 E344_friction_work.py {E344|E345}
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.special import i0
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, VEV, LAM
from E232_radiation_only_removal import dV_deg, TAU, TC, ETA0
from E280_expansion_selection import Vdeg, dVdb2
import E297_cycles_reregistered as E297
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TRUN = E297.TRUN; INJ = E297.INJ
paired = E297.paired


def a_eff(amax):
    c = 0.5 * math.log(amax)
    return (math.exp(-2 * c) * float(i0(2 * c))) ** -0.5          # ⟨a^-2⟩ = e^{-2c} I0(2c)


def run(args):
    arm, P, amax, seed, sgn, heat, dtfac = args[:7]
    mode = args[7] if len(args) > 7 else "cycle"
    A_EFF = a_eff(amax) if P else 1.0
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
    sg_a = -1.0 if mode in ("inverted", "friction_neg") else 1.0
    G0 = args[8] if len(args) > 8 else 0.0
    FRIC = ("friction_only", "friction_neg", "friction_const", "friction_phase")
    PHI = args[9] if len(args) > 9 else 0.0; AMP = args[10] if len(args) > 10 else 1.0
    def Hf(t):
        if tf is None or not P or mode == "const_a": return 0.0
        if mode == "friction_const": return G0
        if mode == "friction_phase": return AMP * H0 * math.sin(2 * math.pi * (t - tf) / P + PHI)
        return sg_a * H0 * math.sin(2 * math.pi * (t - tf) / P)
    def aof(t):
        if tf is None or not P or mode in FRIC: return 1.0
        if mode == "const_a": return A_EFF
        return math.exp(sg_a * H0 * P / (2 * math.pi) * (1 - math.cos(2 * math.pi * (t - tf) / P)))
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
        if mode in FRIC:   # a ≡ 1, friction only: dE/dt = −H Σ w v² + Σ w ∂_tV
            return float(np.sum(w * (-Hh * v * v + dVb * db2(t))))
        return float(A * np.sum(w * (Hh * (Vv - 0.5 * v * v) + dVb * db2(t))) - Hh * np.sum(ds * ds) / (2 * dx * A))
    a_ = acc(s, t); nstep = 0; rec = []; nxt = None; E25 = []; cyc = []; ncyc = 1; inj = []; nxt_inj = None
    WH = 0.0; KI = 0.0; WV = 0.0; d_prev = None
    def diag(v, t, dVb):
        A = aof(t); K2 = float(np.sum(w * v * v)); return (-Hf(t) * K2, K2, float((1.0 if mode in FRIC else A) * np.sum(w * dVb * db2(t))))
    Erun = None; W = 0.0; r_prev = None; resid_max = 0.0; scale = 0.0; E0 = None
    hT = np.array([0.0] + [h[0] for h in heat]) if heat else None; hV = np.array([0.0] + [h[1] for h in heat]) if heat else None
    while True:
        Hc = Hf(t + 0.5 * dt)
        v += 0.5 * dt * a_; v *= math.exp(-0.5 * Hc * dt); s += dt * v; t += dt; a_, Vv, dVb = fields(s, t); v *= math.exp(-0.5 * Hc * dt); v += 0.5 * dt * a_
        nstep = nstep + 1
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf; nxt_inj = tf + INJ; E0 = energy(s, v, t); r_prev = rhs(s, v, t); W = 0.0; E25.append((0.0, E0)); d_prev = diag(v, t, dVdb2(s, b2f(t), eta))
            continue
        if tf is None: continue
        r = rhs(s, v, t, Vv, dVb); W += 0.5 * (r + r_prev) * dt; r_prev = r
        dd = diag(v, t, dVb); WH += 0.5 * (dd[0] + d_prev[0]) * dt; KI += 0.5 * (dd[1] + d_prev[1]) * dt; WV += 0.5 * (dd[2] + d_prev[2]) * dt; d_prev = dd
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
    return dict(mode=mode, arm=arm, P=P, amax=amax, seed=seed, sgn=sgn, dtfac=dtfac, tf=tf, df=at(TRUN)[2] - at(30)[2], kinks_end=rec[-1][1],
                rec=rec[::5], cycles=cyc, E25=E25, inj=inj, cons_resid_max=resid_max, cons_scale=scale, cons_rel=resid_max / max(scale, 1e-12), W_H=WH, K_int=KI, W_V=WV, W_tot=W, W_geo=W - WV)




SEEDS_NEW = list(range(7000, 7016))
D = lambda n: os.path.join(ROOT, "DATA", n)


def mstat(x):
    x = np.asarray(x, float); se = float(x.std(ddof=1) / math.sqrt(x.size)); return dict(n=int(x.size), mean=float(x.mean()), se=se, z=float(x.mean() / se) if se > 0 else 0.0)


KEEP = ("mode", "arm", "P", "amax", "seed", "sgn", "dtfac", "df", "kinks_end", "cons_rel", "W_H", "K_int", "W_V", "W_tot", "W_geo")

if __name__ == "__main__":
    what = sys.argv[1]; t0 = time.time()
    E = json.load(open(D("E344_friction_work.json"))); st = [r for r in E["runs"] if r["arm"] == "STATIC"]
    fo = [r for r in E["runs"] if r["arm"] == "FRICTION_ONLY"]; neg = [r for r in json.load(open(D("E345_timing_control.json")))["runs"] if r["arm"] == "FRIC_NEG"]
    if what == "check":
        r = run(("PH000", 200, 1.9, 7000, 1, None, 1.0, "friction_phase", 0.0, 0.0, 1.0)); ref = [x for x in fo if x["seed"] == 7000 and x["sgn"] == 1][0]
        out = dict(experiment="E351-0", bitwise_equal=bool(r["df"] == ref["df"] and r["W_H"] == ref["W_H"]), df=(r["df"], ref["df"]), W_H=(r["W_H"], ref["W_H"]))
        json.dump(out, open(D("E351_0_check.json"), "w"), indent=1); print(out, flush=True)
    GM = -725.2 / 3.8997e6
    SPEC = [("PH045", "friction_phase", 0.0, math.pi / 4, 1.0), ("PH090", "friction_phase", 0.0, math.pi / 2, 1.0), ("PH225", "friction_phase", 0.0, 5 * math.pi / 4, 1.0),
            ("PH270", "friction_phase", 0.0, 3 * math.pi / 2, 1.0), ("AMP50_000", "friction_phase", 0.0, 0.0, 0.5), ("AMP50_180", "friction_phase", 0.0, math.pi, 0.5),
            ("CONST_M", "friction_const", GM, 0.0, 1.0), ("CONST_P", "friction_const", -GM, 0.0, 1.0)]
    os.makedirs(D("E351_arms"), exist_ok=True)
    if what == "arm":      # run 2+: one arm per call, cached (run 1 stopped at the 2-h background limit)
        for name in sys.argv[2:]:
            a_, m_, g_, ph_, amp_ = [x for x in SPEC if x[0] == name][0]
            jobs = [(a_, 200, 1.9, sd, sg, None, 1.0, m_, g_, ph_, amp_) for sd in SEEDS_NEW for sg in (1, -1)]
            with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
            json.dump([{k: r[k] for k in KEEP} for r in runs], open(os.path.join(D("E351_arms"), name + ".json"), "w"))
            print("arm done", name, time.time() - t0, flush=True)
    if what in ("E351", "collect"):
        spec = [("PH045", "friction_phase", 0.0, math.pi / 4, 1.0), ("PH090", "friction_phase", 0.0, math.pi / 2, 1.0), ("PH225", "friction_phase", 0.0, 5 * math.pi / 4, 1.0),
                ("PH270", "friction_phase", 0.0, 3 * math.pi / 2, 1.0), ("AMP50_000", "friction_phase", 0.0, 0.0, 0.5), ("AMP50_180", "friction_phase", 0.0, math.pi, 0.5),
                ("CONST_M", "friction_const", GM, 0.0, 1.0), ("CONST_P", "friction_const", -GM, 0.0, 1.0)]
        if what == "collect":
            slim = [r for (a, *_) in spec for r in json.load(open(os.path.join(D("E351_arms"), a + ".json")))]
        else:
            jobs = [(a, 200, 1.9, sd, sg, None, 1.0, m, g, ph, amp) for (a, m, g, ph, amp) in spec for sd in SEEDS_NEW for sg in (1, -1)]
            with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
            slim = [{k: r[k] for k in KEEP} for r in runs]
        A = {a: [r for r in slim if r["arm"] == a] for a, *_ in spec}; A["PH000"] = fo; A["PH180"] = neg
        key = lambda r: (r["seed"], r["sgn"]); sd = {key(r): r["df"] for r in st}
        def dvec(R): return {key(r): r["df"] - sd[key(r)] for r in R}
        def comb(ws):     # paired mean/SE of sum_i w_i Δf_i over common keys
            ks = sorted(set.intersection(*[set(dvec(A[a])) for a in ws]))
            x = np.array([sum(w * dvec(A[a])[k] for a, w in ws.items()) for k in ks]); se = float(x.std(ddof=1) / math.sqrt(x.size))
            return dict(n=int(x.size), mean=float(x.mean()), se=se, z=float(x.mean() / se) if se > 0 else 0.0)
        rows = {a: dict(df_paired=paired(A[a], st), W_H=mstat([r["W_H"] for r in A[a]]), K_int=mstat([r["K_int"] for r in A[a]])) for a in A}
        C4 = comb({"PH000": .25, "PH090": .25, "PH180": .25, "PH270": .25})
        Ef = comb({"PH000": .5, "PH180": .5}); Of = comb({"PH000": .5, "PH180": -.5})
        Eh = comb({"AMP50_000": .5, "AMP50_180": .5}); Oh = comb({"AMP50_000": .5, "AMP50_180": -.5})
        dM = comb({"CONST_M": 1, "PH000": -1}); dPM = comb({"CONST_P": 1, "CONST_M": -1})
        wh_ok = abs(rows["CONST_M"]["W_H"]["mean"] / 725.2 - 1) < 0.10
        RE = Eh["mean"] / Ef["mean"] if abs(Ef["mean"]) > 2 * Ef["se"] else None; RO = Oh["mean"] / Of["mean"] if abs(Of["mean"]) > 2 * Of["se"] else None
        d_scored = RE is not None and RO is not None
        E351d = bool(d_scored and 0 <= RE <= 0.375 and 0.25 <= RO <= 1.0)
        # E351e: harmonic fit at six phases
        ph = {"PH000": 0.0, "PH045": math.pi / 4, "PH090": math.pi / 2, "PH180": math.pi, "PH225": 5 * math.pi / 4, "PH270": 3 * math.pi / 2}
        y = np.array([rows[a]["df_paired"]["mean"] for a in ph]); s = np.array([rows[a]["df_paired"]["se"] for a in ph]); f = np.array(list(ph.values()))
        X = np.stack([np.ones_like(f), np.cos(f), np.sin(f), np.cos(2 * f), np.sin(2 * f)], 1) / s[:, None]
        coef, *_ = np.linalg.lstsq(X, y / s, rcond=None); chi2 = float(np.sum((X @ coef - y / s) ** 2)); dof = len(f) - 5
        out = dict(experiment="E351", gamma_m=GM, runs=slim, rows=rows, C4=C4, even_full=Ef, odd_full=Of, even_half=Eh, odd_half=Oh, R_E=RE, R_O=RO,
                   constM_minus_FO=dM, constP_minus_constM=dPM, harmonic_fit=dict(coef=dict(zip(["C", "A", "B", "C2", "D2"], map(float, coef))), chi2=chi2, dof=dof, red_chi2=chi2 / dof),
                   E351a=bool(C4["z"] < -3), E351b_Wmatch=bool(wh_ok), E351b=(bool(dM["z"] > 3) if wh_ok else None), E351c=bool(dPM["z"] > 2),
                   E351d_scored=bool(d_scored), E351d=E351d, E351e=bool(chi2 / dof < 4), cons_rel_max=max(r["cons_rel"] for r in slim), wall_s=time.time() - t0)
        out["H44_5"] = bool(out["E351a"] and out["E351c"] and out["E351d"] and out["E351e"])
        json.dump(out, open(D("E351_phase_scan.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k not in ("runs", "rows")}, indent=1), flush=True)
        for a in rows: print(a, rows[a]["df_paired"], rows[a]["W_H"]["mean"], flush=True)
