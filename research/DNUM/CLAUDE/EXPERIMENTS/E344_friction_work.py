"""CLAUDE-DNUM E344–E345 (CP43 Track B; registered in CLAUDE/VALIDATION/CP43_preregistration.md before any run).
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
    FRIC = ("friction_only", "friction_neg", "friction_const")
    def Hf(t):
        if tf is None or not P or mode == "const_a": return 0.0
        if mode == "friction_const": return G0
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
    if what == "E344":
        jobs = [("STATIC", 0, 1.0, sd, sg, None, 1.0, "cycle") for sd in SEEDS_NEW for sg in (1, -1)]
        jobs += [(a, 200, 1.9, sd, sg, None, 1.0, m) for (a, m) in (("C200_19", "cycle"), ("CONST_A", "const_a"), ("FRICTION_ONLY", "friction_only"), ("INVERTED", "inverted"))
                 for sd in SEEDS_NEW for sg in (1, -1)]
        with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
        slim = [{k: r[k] for k in KEEP} for r in runs]
        old = {(r["arm"], r["seed"], r["sgn"]): r["df"] for r in json.load(open(D("E329_independent_replication.json")))["runs"]}
        old.update({(r["arm"], r["seed"], r["sgn"]): r["df"] for r in json.load(open(D("E331_mechanism_controls.json")))["runs"]})
        same = [old.get((r["arm"], r["seed"], r["sgn"])) == r["df"] for r in slim]
        st = [r for r in slim if r["arm"] == "STATIC"]; arms = ("C200_19", "CONST_A", "FRICTION_ONLY", "INVERTED")
        rows = {}
        for a in arms:
            R = [r for r in slim if r["arm"] == a]
            rows[a] = dict(df_paired=paired(R, st), W_H=mstat([r["W_H"] for r in R]), W_geo=mstat([r["W_geo"] for r in R]),
                           W_V=mstat([r["W_V"] for r in R]), K_int=mstat([r["K_int"] for r in R]))
        rows["STATIC"] = dict(W_H=mstat([r["W_H"] for r in st]), K_int=mstat([r["K_int"] for r in st]), W_geo=mstat([r["W_geo"] for r in st]))
        fo = rows["FRICTION_ONLY"]; gamma0 = -fo["W_H"]["mean"] / fo["K_int"]["mean"]
        neg = [a for a in arms if rows[a]["df_paired"]["significant"] and rows[a]["df_paired"]["mean"] < 0]
        out = dict(experiment="E344", runs=slim, rows=rows, E344_0=bool(all(same)), n_bitwise=int(sum(same)),
                   E344a=bool(fo["W_H"]["z"] < -3), sig_neg_arms=neg, E344b=bool(all(rows[a]["W_geo"]["mean"] < 0 and rows[a]["W_geo"]["z"] < -2 for a in neg)),
                   gamma0=gamma0, cons_rel_max=max(r["cons_rel"] for r in slim), wall_s=time.time() - t0)
        json.dump(out, open(D("E344_friction_work.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "runs"}, indent=1), flush=True)
    if what == "E345":
        e = json.load(open(D("E344_friction_work.json"))); g0 = e["gamma0"]
        jobs = [(a, 200, 1.9, sd, sg, None, 1.0, m, g0) for (a, m) in (("FRIC_CONST", "friction_const"), ("FRIC_NEG", "friction_neg")) for sd in SEEDS_NEW for sg in (1, -1)]
        with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
        slim = [{k: r[k] for k in KEEP} for r in runs]
        st = [r for r in e["runs"] if r["arm"] == "STATIC"]; fo = [r for r in e["runs"] if r["arm"] == "FRICTION_ONLY"]
        rows = {a: dict(df_paired=paired([r for r in slim if r["arm"] == a], st), W_H=mstat([r["W_H"] for r in slim if r["arm"] == a]),
                        K_int=mstat([r["K_int"] for r in slim if r["arm"] == a])) for a in ("FRIC_CONST", "FRIC_NEG")}
        pfo = e["rows"]["FRICTION_ONLY"]["df_paired"]; pc = rows["FRIC_CONST"]["df_paired"]
        dCF = paired([r for r in slim if r["arm"] == "FRIC_CONST"], fo)   # paired CONST − FO (same seeds)
        comb = math.sqrt(pc["se"] ** 2 + pfo["se"] ** 2)
        pn = rows["FRIC_NEG"]["df_paired"]
        out = dict(experiment="E345", gamma0=g0, runs=slim, rows=rows, FO_ref=pfo, const_minus_FO_paired=dCF, combined_se=comb,
                   E345a=bool(abs(pc["mean"] - pfo["mean"]) < 2 * comb), E345b=bool(not (pn["significant"] and pn["mean"] < 0)),
                   cons_rel_max=max(r["cons_rel"] for r in slim), wall_s=time.time() - t0)
        out["H43_3"] = bool(e["E344b"] and out["E345a"] and out["E345b"])
        json.dump(out, open(D("E345_timing_control.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "runs"}, indent=1), flush=True)
