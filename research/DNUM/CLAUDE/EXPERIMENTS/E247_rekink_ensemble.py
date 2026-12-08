"""
CLAUDE-DNUM E247 — REKINK ensemble (CP36; PRS23 'isolate wall-localised excitations'). Registered in
CLAUDE/VALIDATION/CP36_preregistration.md (committed b753256 before this run).
Protocol = E232 SINK (identical model, seeds 5000–5007, ±η, L = 2000, dx = 0.1, τ_Q = 32, sink from t_f' + 30 every 0.5) PLUS, at
each sink step, every wall whose nearest neighbour is > 16 away is REPLACED within |x − x_w| < 6 (cos² taper to 8) by the ideal
boosted kink (quasi-static profile at the current b(t)) with the same zero-crossing position and velocity u = −∫s_t s_x/∫s_x²
(exact for a boosted kink). This deletes shape-mode excitation and near-wall radiation but keeps translation, tails, collisions.
 E247a  isolated boosted kink u = 0.1 keeps u within 2 % over t = 200 under REKINK.
 E247b  kinks(400) < 0.8 kinks(30).
 E247c  DECISIVE: Δf_L = f_L(400) − f_L(30) < 0.15 ⇒ wall-localised excitations drive the CP35 residual; > 0.20 (with E247b) ⇒
        they are not necessary; 0.15–0.20 inconclusive.
 E247d  REPORTED: mean signed wall velocity (+ toward heavy), replaced-wall fraction, energy removed.
CALIBRATION-DRIVEN REVISION (before any ensemble run; recorded in the JSON): the first design (replacement every 0.5, ratio
estimator) FAILED E247a (u 0.1 -> 0.1132, +13 %): each replacement of a lattice-evolved wall by the continuum boosted profile
kicks |u| by ~6.5e-4 (lattice dispersion ~ (k dx)²/24). Calibration-only scan (u = 0.1 / 0.3 over t = 200):
momentum-conserving@0.5 +15.5 %; position-displacement@0.5 −10.9 %; position@1 −6.4 %/−6.6 %; ratio@1 +3.0 %/+3.2 %;
position@2 −2.7 %/−3.1 %; ratio@2 −1.2 %/−1.1 %  -> adopted: ratio estimator, replacement every DT_R = 2.0 (sink still every 0.5).
Wall excitations are then removed within ≤ 2 time units (< 0.4 shape-mode period 2π/1.219); radiation emitted in that time stays
inside the replacement window. The symmetric residual |u| bias (−1 %) does not prefer either vacuum.
Output: DATA/E247_rekink_ensemble.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, VEV
from E232_radiation_only_removal import sink, dV_deg, TAU, TC, ETA0, at
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
W_R, W_T, ISO = 6.0, 2.0, 16.0
MODE = "ratio"
DT_R = 2.0   # replacement interval: calibration-driven revision (see docstring); first design 0.5 failed E247a


def profile_table(eta, b):
    y = np.linspace(-12, 12, 48001); th = np.tanh(y)
    dxdy = 1 / (b * math.sqrt(LAM / 2) * np.sqrt(1 + eta * np.tanh(b * th / VEV)**3))
    xs = np.concatenate([[0], np.cumsum(0.5 * (dxdy[1:] + dxdy[:-1]) * np.diff(y))]); xs -= np.interp(0.0, y, xs)
    return xs, b * th


def rekink(s, v, eta, b, dx, x, prev=None, dtr=0.5):
    xs, ps = profile_table(eta, b)
    prof = lambda z: np.interp(z, xs, ps, left=-b, right=b)
    i = np.nonzero(np.sign(s[1:]) * np.sign(s[:-1]) < 0)[0]
    if i.size == 0: return s, v, [], 0, np.zeros(0)
    x0 = x[i] - s[i] * dx / (s[i + 1] - s[i]); rising = s[i + 1] > s[i]
    gaps = np.diff(x0); near = np.full(x0.size, 1e9)
    near[:-1] = np.minimum(near[:-1], gaps); near[1:] = np.minimum(near[1:], gaps)
    sx = np.gradient(s, dx); us = []; nrep = 0; hw = int((W_R + W_T) / dx) + 2
    zz = np.arange(-W_R, W_R + dx / 2, dx); kp = np.gradient(prof(zz), dx); mrest = float(np.sum(kp * kp) * dx)
    for k in range(x0.size):
        if near[k] <= ISO: continue
        c0 = i[k]; lo, hi = max(c0 - hw, 0), min(c0 + hw + 2, s.size)
        xx = x[lo:hi]; d = np.abs(xx - x0[k]); core = d < W_R
        dirn = 1.0 if rising[k] else -1.0
        if MODE == "position":   # velocity from zero-crossing displacement since the previous replacement step
            if prev is None or prev.size == 0: continue
            j = int(np.argmin(np.abs(prev - x0[k]))); dd = x0[k] - prev[j]
            if abs(dd) > 1.0: continue
            u = dd / dtr
        elif MODE == "ratio":
            u = -float(np.sum(v[lo:hi][core] * sx[lo:hi][core]) / np.sum(sx[lo:hi][core]**2))
        else:   # momentum-conserving: window momentum of the ideal boosted kink = u γ M_rest(window) = measured window momentum
            P = -float(np.sum(v[lo:hi][core] * sx[lo:hi][core]) * dx); q = P / mrest; u = q / math.sqrt(1 + q * q)
        u = max(min(u, 0.95), -0.95); g = 1 / math.sqrt(1 - u * u)
        sid = prof(dirn * g * (xx - x0[k])); h = 1e-3
        sidx = (prof(dirn * g * (xx - x0[k] + h)) - prof(dirn * g * (xx - x0[k] - h))) / (2 * h)
        vid = -u * sidx
        c = np.where(d < W_R, 1.0, np.where(d < W_R + W_T, np.cos(0.5 * math.pi * (d - W_R) / W_T)**2, 0.0))
        s[lo:hi] = (1 - c) * s[lo:hi] + c * sid; v[lo:hi] = (1 - c) * v[lo:hi] + c * vid; nrep += 1
        heavy_right = (eta > 0) == bool(rising[k])          # heavy vacuum s·sign(eta) > 0
        us.append(u if heavy_right else -u)
    return s, v, us, nrep, x0


def run(args):
    seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    eta = sgn * ETA0
    acc = lambda s, t: lap(s, dx) - dV_deg(s, b2f(t), eta)
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None; nsink = None; removed = 0.0; ubuf = []; repl = []; prevx = None; nrek = None
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf
        if tf is not None:
            if t >= tf + 30 and (nsink is None or t >= nsink):
                b = math.sqrt(b2f(t))
                e0 = float(np.sum(0.5 * v * v) * dx)
                if nrek is None or t >= nrek:
                    s, v, us, nrep, prevx = rekink(s, v, eta, b, dx, x, prevx, DT_R); ubuf += us; repl.append(nrep)
                    nrek = (nrek or t) + DT_R
                s, v, de = sink(s, v, b, dx); removed += e0 - float(np.sum(0.5 * v * v) * dx)
                a = acc(s, t); nsink = (nsink or t) + 0.5
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                um = float(np.mean(ubuf)) if ubuf else float("nan")
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, um, removed, int(np.mean(repl)) if repl else 0))
                ubuf = []; repl = []; nxt += 10.0
            if t >= tf + 400.5: break
    return dict(seed=seed, sgn=sgn, tf_minus_tc=tf - TC, rec=rec)


def calibration():
    from E232_radiation_only_removal import kink_profile
    Lx, dx = 400.0, 0.1; dt = 0.025; x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); eta = ETA0
    u = 0.1; gam = 1 / math.sqrt(1 - u * u); h = 1e-3
    s = kink_profile(gam * x, eta); v = -u * gam * (kink_profile(gam * x + h, eta) - kink_profile(gam * x - h, eta)) / (2 * h)
    acc = lambda s: lap(s, dx) - dV_deg(s, VEV**2, eta)
    a = acc(s); t = 0.0; ns = 0.5; nr = DT_R; pos = []; prevx = None
    def wallpos(s):
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]
        return x[j] - s[j] * dx / (s[j + 1] - s[j])
    while t < 200:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a
        if t >= nr - 1e-9:
            s, v, _, _, prevx = rekink(s, v, eta, VEV, dx, x, prevx, DT_R); a = acc(s); nr += DT_R
        if t >= ns - 1e-9:
            s, v, _ = sink(s, v, VEV, dx); a = acc(s); ns += 0.5
        if abs(t - round(t)) < dt / 2: pos.append((round(t), wallpos(s)))
    pos = np.array(pos); um = np.polyfit(pos[20:, 0], pos[20:, 1], 1)[0]
    return dict(u_set=u, u_measured=float(um), rel=float(abs(um - u) / u))


if __name__ == "__main__":
    cal = calibration(); print("cal", cal, flush=True)
    jobs = [(5000 + sd, sg) for sd in range(8) for sg in (+1, -1)]
    with Pool(4) as p:
        runs = p.map(run, jobs, chunksize=1)
    def st(k, dtt):
        pm = np.array([np.mean([at(r["rec"], dtt)[k] for r in runs if r["seed"] == sd]) for sd in sorted({r["seed"] for r in runs})])
        return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(len(pm)))
    times = [z[0] for z in runs[0]["rec"]]
    S = dict(fL30=st(2, 30), fL400=st(2, 400), kinks30=st(1, 30), kinks400=st(1, 400), removed400=st(4, 400),
             traj=[(tt, st(2, tt)[0], st(1, tt)[0]) for tt in times])
    uu = [z[3] for r in runs for z in r["rec"] if z[0] > 30 and not math.isnan(z[3])]
    S["mean_signed_u"] = (float(np.mean(uu)), float(np.std(uu) / math.sqrt(len(uu))))
    S["replaced_per_step_at30"] = st(5, 40)
    e232 = json.load(open(os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json")))["summary"]
    d = S["fL400"][0] - S["fL30"][0]
    v = dict(E247a=bool(cal["rel"] < 0.02), E247b=bool(S["kinks400"][0] < 0.8 * S["kinks30"][0]),
             E247c_excitations_drive=bool(d < 0.15), E247c_not_necessary=bool(d > 0.20 and S["kinks400"][0] < 0.8 * S["kinks30"][0]),
             E247d_reported=True)
    failed_designs = dict(note="calibration-only scan before the ensemble; u_meas/u_set - 1 at u = 0.1 / 0.3 over t = 200",
        ratio_0p5=[+0.1317, None], momentum_0p5=[+0.1552, None], position_0p5=[-0.1089, None], position_1=[-0.0639, -0.0662],
        ratio_1=[+0.0305, +0.0325], position_2=[-0.0267, -0.0309], ratio_2_adopted=[-0.0124, -0.0105])
    out = dict(experiment="E247", calibration=cal, failed_designs=failed_designs, runs=runs, summary=S, delta_fL=d,
               E232_SINK_reference=dict(fL30=e232["SINK"]["fL30"], fL400=e232["SINK"]["fL400"]), verdict=v)
    print(json.dumps({k: S[k] for k in ("fL30", "fL400", "kinks30", "kinks400", "mean_signed_u")}), d, json.dumps(v), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E247_rekink_ensemble.json"), "w"), indent=1)
