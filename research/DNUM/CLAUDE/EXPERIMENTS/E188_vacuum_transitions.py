"""
CLAUDE-DNUM E188 — distributed vacuum transitions, domain walls and bubble controls (PRS18 §8 / VO14 §10).

Literature: Coleman–De Luccia 1980, Kibble 1976, Zurek 1985, Laguna–Zurek 1997, Dziarmaga/Kibble–Volovik inhomogeneous
quenches, Living Rev. Relativ. 'Cosmology using numerical relativity' (doi 10.1007/s41114-025-00058-z): ALL RECALLED / UNREAD.
Scope: 1+1 Minkowski classical scalar field. No gravity. No tunnelling (bubbles are seeded as initial data).

PART A — E172d (registered in CP30, not executed): energy bookkeeping with an external density n(t, x).
  L = (1/2) s_t^2 - (1/2) s_x^2 - V(s) - n(t,x) A(s),  V = -mu^2 s^2/2 + lam s^4/4,  A = s^2/(2 Mc2)
  H = ∫ [ (1/2) s_t^2 + (1/2) s_x^2 + V + n A ] dx,   dH/dt = ∫ (d_t n) A(s) dx   (reflecting boundaries).
PART B — re-entry into the Z2-broken phase (expansion after a bounce: n falls through n_t), linear-in-time quench
  m_eff^2 = mu^2 (n/n_t - 1), n = n_t exp(-(t - t_c(x))/tau_Q). Seeds: uncorrelated white noise of amplitude 1e-6, or a
  correlated uniform seed. Kinks counted as sign changes of the spatially smoothed field after it has settled.
PART C — seeded true-vacuum bubble: V = lam/4 (s^2 - v^2)^2 + eps s, thin-wall 1+1 prediction R(t)^2 - t^2 = R_c^2 with
  R_c = sigma_w / dE, sigma_w = (2 sqrt 2 / 3) sqrt(lam) v^3, dE = 2 eps v.
PRE-REGISTERED:
 E188a  (= E172d) |H(T) - H(0) - ∫∫ d_t n A| / ∫∫ |d_t n A| < 1e-3 (CP30 parameters, n capped at e^4 n_t, T = 40).
 E188b  uncorrelated seeds produce kinks (count > 0) for every tau_Q in {2, 4, 8, 16, 32}; a correlated seed produces 0.
 E188c  kink number decreases monotonically with tau_Q (homogeneous quench); the fitted exponent is REPORTED and compared
        with mean-field values 1/3 (underdamped) and 1/4 (overdamped) — no pass/fail on the exponent.
 E188d  distributed quench with subluminal phase speed V = 0.2 produces fewer kinks than the homogeneous quench at the same
        tau_Q = 8 (inhomogeneous-quench suppression); V = 10 within 30 % of homogeneous.
 E188e  bubble: measured R(t) (where s crosses 0) agrees with sqrt(R_c^2 + (t - t0)^2) within 5 % for t - t0 in [5, 30]
        after seeding at rest with R0 = R_c (thin wall: eps small).
Output: DATA/E188_vacuum_transitions.json
"""
import json, os, math
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rng = np.random.default_rng(188)
MU, LAM, MC2 = 1.0, 0.05, 20.0
NT = MU * MU * MC2; VEV = MU / math.sqrt(LAM)


def lap(s, dx):
    l = np.empty_like(s)
    l[1:-1] = (s[2:] - 2 * s[1:-1] + s[:-2]) / dx**2
    l[0] = 2 * (s[1] - s[0]) / dx**2; l[-1] = 2 * (s[-2] - s[-1]) / dx**2       # reflecting (Neumann)
    return l


def energy(s, v, n, dx):
    sx = np.diff(s) / dx
    dens = 0.5 * v**2 - 0.5 * MU**2 * s**2 + 0.25 * LAM * s**4 + n * s**2 / (2 * MC2)
    w = np.full_like(s, dx); w[0] = w[-1] = dx / 2
    return float(np.sum(dens * w) + 0.5 * np.sum(sx**2) * dx)


def part_A(T=40.0, dx=0.05, cfl=0.25, cap=4.0, L=20.0, t0=10.0, tau=2.0):
    x = np.arange(-60, 60 + dx / 2, dx); dt = cfl * dx
    tc = t0 + x * x / (2 * L)
    nf = lambda t: NT * np.exp(np.minimum((t - tc) / tau, cap))
    dnf = lambda t: np.where((t - tc) / tau < cap, nf(t) / tau, 0.0)
    s = np.full_like(x, VEV); v = np.zeros_like(x)
    acc = lambda s, t: lap(s, dx) + MU**2 * s - LAM * s**3 - nf(t) * s / MC2
    w = np.full_like(x, dx); w[0] = w[-1] = dx / 2
    src = lambda s, t: float(np.sum(dnf(t) * s**2 / (2 * MC2) * w))
    srcabs = src
    H0 = energy(s, v, nf(0.0), dx); work = 0.0; workabs = 0.0
    t = 0.0; a = acc(s, t); q_prev = src(s, t)
    nsteps = int(round(T / dt))
    for _ in range(nsteps):                      # velocity Verlet; source integrated with the trapezoid rule
        v += 0.5 * dt * a; s += dt * v; t += dt
        a = acc(s, t); v += 0.5 * dt * a
        q = src(s, t); work += 0.5 * dt * (q + q_prev); workabs += 0.5 * dt * (abs(q) + abs(q_prev)); q_prev = q
    H1 = energy(s, v, nf(t), dx)
    return dict(H0=H0, H1=H1, work=work, rel_err=abs(H1 - H0 - work) / workabs, dt=dt)


def count_kinks(s, dx, smooth=2.0):
    k = int(round(3 * smooth / dx)); g = np.exp(-0.5 * (np.arange(-k, k + 1) * dx / smooth)**2); g /= g.sum()
    ss = np.convolve(s, g, mode="same")[k:-k]
    sg = np.sign(ss); sg = sg[sg != 0]
    return int(np.sum(sg[1:] != sg[:-1]))


def quench(tau_Q, seed="noise", V=None, Lx=400.0, dx=0.1, cfl=0.25, t_settle=60.0, cap=30.0):
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    t0 = 20.0
    tc = np.full_like(x, t0) if V is None else t0 + np.abs(x) / V
    tend = tc.max() + 4 * tau_Q + t_settle
    nf = lambda t: NT * np.exp(np.clip(-(t - tc) / tau_Q, -30, cap))
    if seed == "noise":
        s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    else:
        s = np.full_like(x, 1e-6); v = np.zeros_like(x)
    acc = lambda s, t: lap(s, dx) + MU**2 * s - LAM * s**3 - nf(t) * s / MC2
    t = 0.0; a = acc(s, t)
    while t < tend:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
    return count_kinks(s, dx), float(np.mean(np.abs(s)) / VEV)


def part_C(lam=0.5, v0=1.0, eps=0.02, dx=0.05, cfl=0.25, T=40.0, Lx=200.0):
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    sw = (2 * math.sqrt(2) / 3) * math.sqrt(lam) * v0**3; dE = 2 * eps * v0; Rc = sw / dE
    m = math.sqrt(2 * lam) * v0                  # kink width ~ 1/m: profile v tanh(m x / 2)
    # false vacuum near +v (V(+v) = +eps v), true vacuum near -v; bubble of -v inside |x| < Rc
    s = v0 * (np.tanh(m * (np.abs(x) - Rc) / 2)); vel = np.zeros_like(x)
    acc = lambda s: lap(s, dx) - lam * s * (s * s - v0 * v0) - eps
    t = 0.0; a = acc(s); rec = []
    while t < T:
        vel += 0.5 * dt * a; s += dt * vel; t += dt; a = acc(s); vel += 0.5 * dt * a
        i = np.where((x > 0) & (s[:-0 or None] > 0))[0]
        if len(i):
            j = i[0]; Rm = x[j - 1] + (x[j] - x[j - 1]) * (-s[j - 1]) / (s[j] - s[j - 1])
            rec.append((t, Rm))
    rec = np.array(rec)
    sel = (rec[:, 0] >= 5) & (rec[:, 0] <= 30)
    pred = np.sqrt(Rc**2 + rec[sel, 0]**2)
    return dict(R_c=Rc, sigma_w=sw, dE=dE, max_rel_dev=float(np.max(np.abs(rec[sel, 1] / pred - 1))),
                samples=[(float(a), float(b), float(math.sqrt(Rc**2 + a * a))) for a, b in rec[::400]])


if __name__ == "__main__":
    out = dict(experiment="E188")
    out["A"] = part_A(); print("A", out["A"], flush=True)
    rows = []
    for tq in (2, 4, 8, 16, 32):
        k, amp = quench(tq); rows.append(dict(tau_Q=tq, kinks=k, mean_abs_over_v=amp)); print(rows[-1], flush=True)
    kc, _ = quench(8, seed="uniform"); out["B_correlated_kinks"] = kc
    out["B"] = rows
    tq = np.array([r["tau_Q"] for r in rows], float); kk = np.array([max(r["kinks"], 1) for r in rows], float)
    out["B_fit_exponent"] = float(-np.polyfit(np.log(tq), np.log(kk), 1)[0])
    drows = []
    for V in (0.2, 0.5, 1.0, 2.0, 10.0):
        k, _ = quench(8, V=V); drows.append(dict(V=V, kinks=k)); print(drows[-1], flush=True)
    out["B_distributed"] = drows
    out["C"] = part_C(); print("C", {k: v for k, v in out["C"].items() if k != "samples"}, flush=True)
    hom8 = [r for r in rows if r["tau_Q"] == 8][0]["kinks"]
    d = {r["V"]: r["kinks"] for r in drows}
    out["verdict"] = dict(
        E188a_E172d=bool(out["A"]["rel_err"] < 1e-3),
        E188b=bool(all(r["kinks"] > 0 for r in rows) and kc == 0),
        E188c=bool(all(rows[i]["kinks"] >= rows[i + 1]["kinks"] for i in range(len(rows) - 1))),
        E188d=bool(d[0.2] < hom8 and abs(d[10.0] - hom8) <= 0.3 * hom8),
        E188e=bool(out["C"]["max_rel_dev"] < 0.05),
        fit_exponent=out["B_fit_exponent"])
    # POST HOC: the registered B runs with tau_Q = 2 and the distributed runs with V <= 2 went NaN (leapfrog instability:
    # uncapped n gives m_eff dt >> 2 at early times) and the 1-realisation counts are small. Re-run with n capped at e^4 n_t
    # (as in E172), Lx = 2000, 3 noise realisations each. Labelled post hoc.
    ph = []
    for tq in (2, 4, 8, 16, 32):
        ks = [quench(tq, Lx=2000.0, cap=4.0)[0] for _ in range(3)]
        ph.append(dict(tau_Q=tq, kinks=ks, mean=float(np.mean(ks)))); print("ph", ph[-1], flush=True)
    phd = []
    for V in (0.2, 0.5, 1.0, 2.0, 10.0):
        ks = [quench(8, V=V, Lx=2000.0, cap=4.0)[0] for _ in range(3)]
        phd.append(dict(V=V, kinks=ks, mean=float(np.mean(ks)))); print("phd", phd[-1], flush=True)
    out["posthoc_B"] = ph; out["posthoc_B_distributed"] = phd
    m = [r["mean"] for r in ph]
    out["posthoc_fit_exponent"] = float(-np.polyfit(np.log([r["tau_Q"] for r in ph]), np.log(np.maximum(m, 1)), 1)[0])
    h8 = [r["mean"] for r in ph if r["tau_Q"] == 8][0]; dd = {r["V"]: r["mean"] for r in phd}
    out["verdict"]["E188c_E188d_note"] = "registered runs invalid (NaN for tau_Q = 2 and V <= 2): FAILED as registered"
    out["verdict"]["posthoc_E188c_monotone"] = bool(all(m[i] >= m[i + 1] for i in range(len(m) - 1)))
    out["verdict"]["posthoc_E188d"] = bool(dd[0.2] < h8 and abs(dd[10.0] - h8) <= 0.3 * h8)
    out["verdict"]["posthoc_fit_exponent"] = out["posthoc_fit_exponent"]
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E188_vacuum_transitions.json"), "w"), indent=1, default=float)
