"""
CLAUDE-DNUM E225 — direct simulation of wall acceleration by radiation vs the E224 static scattering force (VO17 priority 2).
Setup: final DEG potential (eta = 0.3), static kink (lighter vacuum at x < 0, heavier at x > 0) at rest at x = 0; a narrow-band
linear wave packet psi = A exp(-(x - x0)^2 / (2 sig^2)) cos(k x) launched toward the wall from the LEFT (k = k_L, x0 = -200) or
the RIGHT (k = k_R, x0 = +200); sig = 40; A = 0.3 (v = 4.47); x ∈ [-700, 700], dx = 0.1, absorbing sponges for |x| > 550.
Wall position X(t) = the point where s = s0 (kink centre), linear interpolation. Wall velocity u = slope of X(t) over the last 150
time units, after the packet has passed.
Prediction (linear scattering, rigid wall): impulse J = F(w) ∫ A_inc(t)^2 dt = F(w) A^2 sig sqrt(pi) / v_g, v_g = k/w,
u_pred = J / M_k (positive = toward the heavier side, +x), F from E224 at the same w.
PRE-REGISTERED (w^2/m_R^2 ≈ 1.5, 3, 4.5 from the E224 grid; both incidences; plus a no-packet control and an A/2 run):
 E225a  sign(u_sim) = sign(u_pred) in all 6 incidence runs.
 E225b  0.7 < u_sim/u_pred < 1.3 in all 6 runs.
 E225c  control: |u| < 1e-4 without a packet; A/2 run: u ratio to the A run within 0.25 ± 0.05 (quadratic in amplitude).
Output: DATA/E225_wall_acceleration.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LAM, ETA = 0.05, 0.3; VEV = math.sqrt(20.0)
E224 = json.load(open(os.path.join(ROOT, "DATA", "E224_wall_scattering.json")))
MK = E224["kink_mass"]


def V(s): return LAM / 4 * (s * s - VEV**2)**2 * (1 + ETA * np.tanh(s / VEV)**3)
def dV(s):
    th = np.tanh(s / VEV); q = s * s - VEV**2
    return LAM * s * q * (1 + ETA * th**3) + (LAM / 4) * q * q * ETA * 3 * th**2 * (1 - th * th) / VEV


ss = np.linspace(-VEV, VEV, 400001)[1:-1]; S0 = float(ss[np.argmax(V(ss))]); S0_ = S0

def kink_table(Y=25.0, n=200001):
    """Exact kink from the first integral: s = v tanh(y), x(y) = ∫ v sech^2(y) / sqrt(2 V(v tanh y)) dy (finite integrand),
    centred at the potential maximum s0. Avoids the overshoot of integrating s' = sqrt(2V) past the vacuum (defect of the first
    implementation, which produced |s| ~ 1e104)."""
    y = np.linspace(-Y, Y, n); sv = VEV * np.tanh(y)
    # exact: s^2 - v^2 = -v^2 sech^2 y, so v sech^2 / sqrt(2V) = 1 / (v sqrt(lam/2) sqrt(1 + eta tanh^3(tanh y))) — bounded
    # (third defect, disclosed: the first table evaluated V(v tanh y) directly, which underflows to 0 where tanh y rounds to 1,
    #  giving x ~ 1e134 and a STEP profile instead of the kink)
    g = 1.0 / (VEV * np.sqrt(LAM / 2) * np.sqrt(1 + ETA * np.tanh(np.tanh(y))**3))
    xc = np.concatenate([[0.0], np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(y))])
    xc -= np.interp(S0_, sv, xc)
    return xc, sv



def kink(x):
    xr = x[x >= 0]; xl = -x[x < 0][::-1]
    fr = solve_ivp(lambda t, y: [math.sqrt(max(2 * V(y[0]), 0))], (0, xr[-1]), [S0], t_eval=xr, rtol=1e-12, atol=1e-14, method="DOP853")
    fl = solve_ivp(lambda t, y: [-math.sqrt(max(2 * V(y[0]), 0))], (0, xl[-1]), [S0], t_eval=xl, rtol=1e-12, atol=1e-14, method="DOP853")
    return np.concatenate([fl.y[0][::-1], fr.y[0]])


def run(args):
    side, w2, A = args
    dx = 0.1; x = np.arange(-700, 700 + dx / 2, dx); dt = 0.25 * dx
    _xc, _sv = kink_table(); s = np.interp(x, _xc, _sv); v = np.zeros_like(x)
    mL2 = E224["mL2"]; mR2 = E224["mR2"]
    if side in ("L", "R"):
        w = math.sqrt(w2); k = math.sqrt(w2 - (mL2 if side == "L" else mR2)); sig = 40.0; x0 = -200.0 if side == "L" else 200.0
        env = A * np.exp(-(x - x0)**2 / (2 * sig**2)); d = 1 if side == "L" else -1
        s = s + env * np.cos(k * x); v = v + d * env * w * np.sin(k * x)
        vg = k / w; T = (200 + 4 * sig) / vg + 300.0
    else:
        T = 600.0
    gam = np.where(np.abs(x) > 550, 0.05 * ((np.abs(x) - 550) / 150)**2, 0.0)
    def acc(s):
        a = np.empty_like(s); a[1:-1] = (s[2:] - 2 * s[1:-1] + s[:-2]) / dx**2; a[0] = a[-1] = 0
        return a - dV(s)
    def pos(s):
        i = np.nonzero((s[:-1] < S0) & (s[1:] >= S0))[0]
        i = i[np.argmin(np.abs(x[i]))]; return x[i] + (S0 - s[i]) / (s[i + 1] - s[i]) * dx
    a = acc(s); t = 0.0; rec = []; nxt = 0.0
    while t < T:
        v += 0.5 * dt * a; v *= (1 - gam * dt); s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a
        if t >= nxt: rec.append((t, pos(s))); nxt += 2.0
    rec = np.array(rec); late = rec[rec[:, 0] > T - 150]
    u = float(np.polyfit(late[:, 0], late[:, 1], 1)[0])
    return dict(side=side, w2=w2, A=A, u_sim=u, X_end=float(rec[-1, 1]))


if __name__ == "__main__":
    G = [r for r in E224["rows"] if "F_R" in r]
    pick = [min(G, key=lambda r: abs(r["w2_over_mR2"] - z)) for z in (1.5, 3.0, 4.5)]
    jobs = [(sd, r["w2"], 0.3) for r in pick for sd in ("L", "R")] + [("none", 0.0, 0.0), ("L", pick[1]["w2"], 0.15)]
    with Pool(4) as p:
        res = p.map(run, jobs, chunksize=1)
    sig = 40.0
    for r in res:
        if r["side"] in ("L", "R"):
            row = min(G, key=lambda z: abs(z["w2"] - r["w2"])); w = math.sqrt(r["w2"]); k = row["kL"] if r["side"] == "L" else row["kR"]
            F = row["F_L"] if r["side"] == "L" else row["F_R"]
            r["F"] = F; r["u_pred"] = F * r["A"]**2 * sig * math.sqrt(math.pi) / (k / w) / MK; r["ratio"] = r["u_sim"] / r["u_pred"]
        print(r, flush=True)
    main = [r for r in res if r["side"] in ("L", "R") and r["A"] == 0.3]
    half = [r for r in res if r["A"] == 0.15][0]; ref = [r for r in main if r["side"] == "L" and r["w2"] == half["w2"]][0]
    ctrl = [r for r in res if r["side"] == "none"][0]
    v = dict(E225a=bool(all(np.sign(r["u_sim"]) == np.sign(r["u_pred"]) for r in main)), E225b=bool(all(0.7 < r["ratio"] < 1.3 for r in main)),
             E225c=bool(abs(ctrl["u_sim"]) < 1e-4 and abs(half["u_sim"] / ref["u_sim"] - 0.25) < 0.05))
    out = dict(experiment="E225", kink_mass=MK, runs=res, verdict=v); print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E225_wall_acceleration.json"), "w"), indent=1)
