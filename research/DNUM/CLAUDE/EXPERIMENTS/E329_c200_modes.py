"""CLAUDE-DNUM E329–E331, E322 — C200_19 investigation (CP42, Track B, natural cosmogenesis; registered in
CLAUDE/VALIDATION/CP42_preregistration.md before any run).
`run` below is E297's run() copied by four mechanical text patches (see make step in the CP42 log):
  modes: "cycle" (identical to E297; checked bit-for-bit, E329-0), "const_a" (a ≡ a_eff = ⟨a^-2⟩^(-1/2) after t_f, H = 0),
         "friction_only" (a ≡ 1, friction H(t)φ̇, exact energy rhs −HΣwv² + Σw∂_tV), "inverted" (a = exp[−c(1−cos)], H → −H).
Usage: python3 E329_c200_modes.py {check|E329|E330|E322|E331}. Output DATA/E3xx_*.json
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
    sg_a = -1.0 if mode == "inverted" else 1.0
    def Hf(t):
        if tf is None or not P or mode == "const_a": return 0.0
        return sg_a * H0 * math.sin(2 * math.pi * (t - tf) / P)
    def aof(t):
        if tf is None or not P or mode == "friction_only": return 1.0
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
        if mode == "friction_only":   # a ≡ 1, friction only: dE/dt = −H Σ w v² + Σ w ∂_tV
            return float(np.sum(w * (-Hh * v * v + dVb * db2(t))))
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
    return dict(mode=mode, arm=arm, P=P, amax=amax, seed=seed, sgn=sgn, dtfac=dtfac, tf=tf, df=at(TRUN)[2] - at(30)[2], kinks_end=rec[-1][1],
                rec=rec[::5], cycles=cyc, E25=E25, inj=inj, cons_resid_max=resid_max, cons_scale=scale, cons_rel=resid_max / max(scale, 1e-12))



SEEDS_NEW = list(range(7000, 7016))


def go(jobs, name, extra=None):
    t0 = time.time()
    with Pool(4) as p: runs = p.map(run, jobs, chunksize=1)
    slim = [{k: r[k] for k in ("mode", "arm", "P", "amax", "seed", "sgn", "dtfac", "df", "kinks_end", "cons_rel")} for r in runs]
    out = dict(experiment=name, runs=slim, wall_s=time.time() - t0)
    if extra: out.update(extra(runs))
    json.dump(out, open(os.path.join(ROOT, "DATA", f"{name}.json"), "w"), indent=1)
    return runs, out


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "check":
        a = E297.run(("C200_19", 200, 1.9, 6000, +1, None, 1.0)); b = run(("C200_19", 200, 1.9, 6000, +1, None, 1.0, "cycle"))
        same = a["df"] == b["df"] and a["kinks_end"] == b["kinks_end"] and a["cons_resid_max"] == b["cons_resid_max"]
        json.dump(dict(experiment="E329-0", bitwise_equal=bool(same), df=(a["df"], b["df"]), a_eff_19=a_eff(1.9)),
                  open(os.path.join(ROOT, "DATA", "E329_0_bitcheck.json"), "w"), indent=1)
        print("E329-0 bitwise:", same, a["df"], b["df"], "a_eff", a_eff(1.9), flush=True)
    if what == "E329":
        jobs = [(a, P, am, sd, sg, None, 1.0, "cycle") for (a, P, am) in (("STATIC", 0, 1.0), ("C200_19", 200, 1.9)) for sd in SEEDS_NEW for sg in (1, -1)]
        def ex(runs):
            pr = paired([r for r in runs if r["arm"] == "C200_19"], [r for r in runs if r["arm"] == "STATIC"])
            return dict(paired=pr, E329a=bool(pr["significant"] and pr["mean"] < 0), cons_rel_max=max(r["cons_rel"] for r in runs))
        _, o = go(jobs, "E329_independent_replication", ex); print(json.dumps({k: o[k] for k in ("paired", "E329a", "cons_rel_max")}), flush=True)
    if what == "E330":
        jobs = [(a, P, am, sd, sg, None, 0.25, "cycle") for (a, P, am) in (("STATIC", 0, 1.0), ("C200_19", 200, 1.9)) for sd in E297.SEEDS for sg in (1, -1)]
        def ex(runs):
            pr = paired([r for r in runs if r["arm"] == "C200_19"], [r for r in runs if r["arm"] == "STATIC"])
            half = json.load(open(os.path.join(ROOT, "DATA", "E302_dt_half.json")))["paired_dt_half"]
            comb = math.sqrt(pr["se"] ** 2 + half["se"] ** 2)
            return dict(paired_dt_quarter=pr, paired_dt_half=half, combined_se=comb, E330a=bool(abs(pr["mean"] - half["mean"]) < 2 * comb),
                        cons_rel_max=max(r["cons_rel"] for r in runs))
        _, o = go(jobs, "E330_dt_quarter", ex); print(json.dumps({k: o[k] for k in ("paired_dt_quarter", "E330a", "cons_rel_max")}), flush=True)
    if what == "E322":
        arms = [(f"C{P}_{int(round(am*10))}", P, am) for P in (150, 200, 250) for am in (1.7, 1.9, 2.1) if not (P == 200 and am == 1.9)]
        jobs = [(a, P, am, sd, sg, None, 1.0, "cycle") for (a, P, am) in arms for sd in SEEDS_NEW[:8] for sg in (1, -1)]
        st = [r for r in json.load(open(os.path.join(ROOT, "DATA", "E329_independent_replication.json")))["runs"] if r["arm"] == "STATIC" and r["seed"] in SEEDS_NEW[:8]]
        def ex(runs):
            rows = {a: paired([r for r in runs if r["arm"] == a], st) for (a, P, am) in arms}
            neg = sum(v["significant"] and v["mean"] < 0 for v in rows.values()); pos = sum(v["significant"] and v["mean"] > 0 for v in rows.values())
            return dict(rows=rows, n_sig_neg=neg, n_sig_pos=pos, E322a=bool(max(neg, pos) >= 3), cons_rel_max=max(r["cons_rel"] for r in runs))
        _, o = go(jobs, "E322_neighbourhood", ex); print(json.dumps({k: o[k] for k in ("rows", "n_sig_neg", "n_sig_pos", "E322a")}), flush=True)
    if what == "E331":
        jobs = [(f"{m.upper()}", 200, 1.9, sd, sg, None, 1.0, m) for m in ("const_a", "friction_only", "inverted") for sd in SEEDS_NEW for sg in (1, -1)]
        rep = json.load(open(os.path.join(ROOT, "DATA", "E329_independent_replication.json")))["runs"]
        st = [r for r in rep if r["arm"] == "STATIC"]; cy = [r for r in rep if r["arm"] == "C200_19"]
        def ex(runs):
            ref = paired(cy, st); rows = {m: paired([r for r in runs if r["mode"] == m], st) for m in ("const_a", "friction_only", "inverted")}
            frac = {m: rows[m]["mean"] / ref["mean"] if ref["mean"] else float("nan") for m in rows}
            return dict(reference_C200_19=ref, rows=rows, fraction_of_effect=frac,
                        E331a=bool(frac["const_a"] >= 0.5), E331b=bool(frac["friction_only"] >= 0.5),
                        E331c=bool(rows["inverted"]["significant"] and np.sign(rows["inverted"]["mean"]) == np.sign(ref["mean"])),
                        cons_rel_max=max(r["cons_rel"] for r in runs))
        _, o = go(jobs, "E331_mechanism_controls", ex); print(json.dumps({k: o[k] for k in o if k != "runs"}), flush=True)
