"""
CLAUDE-DNUM E288 — independent reproduction of radiation-driven recoil reversal (CP39; registered in
CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run). Written from the physics statement only; no E275 code is
imported (E275 JSON is read only for the E288a comparison and to exclude its frequencies).
Physics: V(φ) = VS² ½ W'(φ/VS)², W'(u) = u(1 − u²)(a + bu + cu²), a = 2.5, b = (m_H − m_L)/4, c = (m_L + m_H)/4 − a, VS = VEV.
Light vacuum u = −1 (x < 0), middle u = 0 (plateau, sub-walls at x = ∓6), heavy u = +1 (x > 0).
Numerics (new): 4th-order Laplacian, dx = 0.08, velocity Verlet dt = 0.02, |x| ≤ 800, sponge |x| > 680 (v *= exp(−γ dt),
γ = 0.5((|x| − 680)/120)²); static profile by implicit linearised gradient flow on a dx = 0.01 grid, then explicit 4th-order
gradient-flow polish on the dynamics grid. Linear R(ω): 2nd-order finite-difference scattering solve on the dx = 0.01 grid with
discrete-dispersion radiation boundary conditions (not ODE shooting).
Momentum: (i) window integral P_w = −∫_{|x|<40} φ_t φ_x dx, ΔP = P_w(end) − P_w(0); (ii) stress flux ΔP = −∫[T¹¹(40) − T¹¹(−40)]dt.
Reversal = ΔP < 0 (toward light) in BOTH estimators; ordinary = ΔP > 0 in both; disagreement = failure.
 E288a R(ω) vs E275a (run frequencies + 10 scan points) to 2 % (relative).
 E288b ABOVE {1.60, 2.00, 2.40, first ω > 2.55 with R > 3R*}, BELOW first four ω ≥ 2.95 with R < 0.1 R* spaced ≥ 0.15, grid step
       0.01 on [1.55, 4.0], excluding ±0.03 of E275 frequencies; A ∈ {0.03, 0.05, 0.1}; T iff ≥ 10/12 reversed AND ≥ 10/12 ordinary.
 E288c control: E232 DNUM kink (η = 0.3, transparent), ω ∈ {1.8, 2.2, 2.6, 3.0} x A ∈ {0.03, 0.05}: ≥ 7/8 ordinary.
 E288d A = 0.03: |ΔP/E_in − pred| < 0.3|pred| in ≥ 6/8, pred = [(1 − R)k_L − (1 + R)k_H]/ω. Sub-wall drift reported.
Output: DATA/E288_recoil_independent.json
"""
import json, os, math, sys, time
import numpy as np
from scipy.linalg import solve_banded
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import LAM, VEV
from E232_radiation_only_removal import dV_deg, ETA0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mL, mH, mM = 1.31717633936, 1.50500713986, 2.5
A_, B_, C_ = mM, (mH - mL) / 4, (mL + mH) / 4 - mM
VS = VEV; WPL = 12.0; XW = 40.0


# ---------- three-vacuum potential ----------
def Wp(u): return u * (1 - u * u) * (A_ + B_ * u + C_ * u * u)
def Wpp(u): return (1 - 3 * u * u) * (A_ + B_ * u + C_ * u * u) + u * (1 - u * u) * (B_ + 2 * C_ * u)
def Wppp(u): return -6 * u * (A_ + B_ * u + C_ * u * u) + 2 * (1 - 3 * u * u) * (B_ + 2 * C_ * u) + u * (1 - u * u) * 2 * C_
def V3(p): u = p / VS; return VS * VS * 0.5 * Wp(u)**2
def dV3(p): u = p / VS; return VS * Wp(u) * Wpp(u)
def ddV3(p): u = p / VS; return Wpp(u)**2 + Wp(u) * Wppp(u)


def Vdeg(s, eta=ETA0):
    th = np.tanh(s / VEV); return (LAM / 4) * (s * s - VEV**2)**2 * (1 + eta * th**3)


def dVdeg(s): return dV_deg(s, VEV**2, ETA0)
def ddVdeg(s, h=1e-5): return (dVdeg(s + h) - dVdeg(s - h)) / (2 * h)


def guess(x, kind):
    if kind == "three":
        return VS * (-0.5 * (1 - np.tanh((x + WPL / 2) * 0.9)) + 0.5 * (1 + np.tanh((x - WPL / 2) * 0.9)))
    return VEV * np.tanh(x * 0.9)


def relax_fine(kind, X=60.0, dx=0.01, iters=60):
    x = np.arange(-X, X + dx / 2, dx); p = guess(x, kind); n = len(x)
    dV = dV3 if kind == "three" else dVdeg; ddV = ddV3 if kind == "three" else ddVdeg
    lo, hi = p[0], p[-1]; dtau = 2.0
    for _ in range(iters):
        lap = np.zeros(n); lap[1:-1] = (p[2:] - 2 * p[1:-1] + p[:-2]) / dx**2
        r = lap - dV(p); r[0] = r[-1] = 0
        ab = np.zeros((3, n)); ab[0, 1:] = -dtau / dx**2; ab[2, :-1] = -dtau / dx**2
        ab[1, :] = 1 + 2 * dtau / dx**2 + dtau * ddV(p); ab[1, 0] = ab[1, -1] = 1; ab[0, 1] = 0; ab[2, -2] = 0
        p = p + solve_banded((1, 1), ab, dtau * r); p[0], p[-1] = lo, hi
    lap = np.zeros(n); lap[1:-1] = (p[2:] - 2 * p[1:-1] + p[:-2]) / dx**2
    return x, p, float(np.max(np.abs((lap - dV(p))[5:-5])))


def R_of_omega(x, p, omega, kind):
    """−ψ'' + U ψ = ω² ψ on the fine grid; incidence from the heavy side (x → +X). Discrete plane waves e^{iqx} with
    (2 − 2cos q dx)/dx² + m² = ω². Unknowns ψ_0..ψ_{n−1}; left: ψ_{-1} = ψ_0 e^{+iq_L dx} (left-moving transmitted e^{−iq_L x});
    right: ψ = I e^{−iq_H x} + r e^{iq_H x}, ghost ψ_n = ψ_{n−1}e^{iq_H dx} + I(e^{−iq_H x_n} − e^{−iq_H x_{n−1}}e^{iq_H dx})."""
    dx = x[1] - x[0]; n = len(x); U = ddV3(p) if kind == "three" else ddVdeg(p)
    mLs, mHs = math.sqrt(U[0]), math.sqrt(U[-1])
    qL = math.acos(1 - (omega**2 - mLs**2) * dx * dx / 2) / dx; qH = math.acos(1 - (omega**2 - mHs**2) * dx * dx / 2) / dx
    ab = np.zeros((3, n), complex); rhs = np.zeros(n, complex)
    ab[1, :] = 2 / dx**2 + U - omega**2; ab[0, 1:] = -1 / dx**2; ab[2, :-1] = -1 / dx**2
    ab[1, 0] += -np.exp(1j * qL * dx) / dx**2
    ab[1, -1] += -np.exp(1j * qH * dx) / dx**2
    xn, xm = x[-1] + dx, x[-1]
    rhs[-1] = (np.exp(-1j * qH * xn) - np.exp(-1j * qH * xm) * np.exp(1j * qH * dx)) / dx**2
    psi = solve_banded((1, 1), ab, rhs)
    # decompose at the right edge: ψ = e^{−iqx} + r e^{iqx} using two points
    a1, a2 = x[-2], x[-1]; M = np.array([[np.exp(1j * qH * a1)], [np.exp(1j * qH * a2)]])
    r = np.linalg.lstsq(M, np.array([psi[-2] - np.exp(-1j * qH * a1), psi[-1] - np.exp(-1j * qH * a2)]), rcond=None)[0][0]
    t = psi[0] / np.exp(-1j * qL * x[0])
    vL = math.sin(qL * dx); vH = math.sin(qH * dx)                      # discrete group velocity ∝ sin(q dx)
    R = abs(r)**2; T = abs(t)**2 * vL / vH
    return float(R), float(T), mLs, mHs


# ---------- dynamics ----------
DX, DT, XB, XS = 0.08, 0.02, 800.0, 680.0


def lap4(p):
    l = np.zeros_like(p)
    l[2:-2] = (-p[4:] + 16 * p[3:-1] - 30 * p[2:-2] + 16 * p[1:-3] - p[:-4]) / (12 * DX * DX)
    return l


def d1(p, i):
    return (-p[i + 2] + 8 * p[i + 1] - 8 * p[i - 1] + p[i - 2]) / (12 * DX)


def profile_on_grid(kind, xf, pf):
    x = np.arange(-XB, XB + DX / 2, DX); far_lo = -VS if kind == "three" else -VEV; far_hi = VS if kind == "three" else VEV
    p = np.interp(x, xf, pf, left=far_lo, right=far_hi); dV = dV3 if kind == "three" else dVdeg
    dtau = 0.15 * DX * DX
    for _ in range(4000):
        g = lap4(p) - dV(p); g[:2] = g[-2:] = 0; p += dtau * g
    res = lap4(p) - dV(p)
    return x, p, float(np.max(np.abs(res[(np.abs(x) < 100)])))


def run_packet(args):
    kind, omega, A, x, p0, R_lin = args
    dV = dV3 if kind == "three" else dVdeg; V = V3 if kind == "three" else Vdeg
    m_heavy = mH; kH = math.sqrt(omega**2 - m_heavy**2); kL = math.sqrt(omega**2 - mL**2)
    w = 20.0; x0 = 140.0; env = A * np.exp(-(x - x0)**2 / (2 * w * w))
    p = p0 + env * np.cos(kH * (x - x0)); v = -omega * env * np.sin(kH * (x - x0))   # left-moving cos(k(x−x0) + ωt)
    gam = np.where(np.abs(x) > XS, 0.5 * ((np.abs(x) - XS) / (XB - XS))**2, 0.0); damp = np.exp(-gam * DT)
    win = np.abs(x) < XW; iL = int(np.argmin(np.abs(x + XW))); iR = int(np.argmin(np.abs(x - XW)))
    def E_of(p, v):
        px = np.gradient(p, DX); return float(np.sum(0.5 * v * v + 0.5 * px * px + V(p)) * DX)
    Ew = E_of(p0, 0 * p0); E_in = E_of(p, v) - Ew
    vgH = kH / omega; t_end = (x0 - WPL / 2 + 100 + 4 * w) / vgH + 40
    nsteps = int(t_end / DT)
    def Pwin(p, v): px = np.gradient(p, DX); return float(-np.sum((v * px)[win]) * DX)
    def T11(p, v, i): px = d1(p, i); return 0.5 * v[i]**2 + 0.5 * px * px - float(V(np.array([p[i]]))[0])
    P0 = Pwin(p, v); flux = 0.0; a = lap4(p) - dV(p); a[:2] = a[-2:] = 0
    f_prev = T11(p, v, iR) - T11(p, v, iL)
    for s in range(nsteps):
        p = p + DT * v + 0.5 * DT * DT * a
        an = lap4(p) - dV(p); an[:2] = an[-2:] = 0
        v = (v + 0.5 * DT * (a + an)) * damp; a = an
        f = T11(p, v, iR) - T11(p, v, iL); flux += -0.5 * (f + f_prev) * DT; f_prev = f
    dP_win = Pwin(p, v) - P0
    # sub-wall positions: crossings of u = −0.5 and +0.5 (three) or 0 (kink)
    def cross(pp, level):
        i = np.nonzero((pp[:-1] - level) * (pp[1:] - level) <= 0)[0]
        i = i[np.argmin(np.abs(x[i]))]; return float(x[i] + (level - pp[i]) / (pp[i + 1] - pp[i]) * DX)
    if kind == "three":
        sh = dict(sub_L_shift=cross(p, -0.5 * VS) - cross(p0, -0.5 * VS), sub_H_shift=cross(p, 0.5 * VS) - cross(p0, 0.5 * VS))
    else:
        sh = dict(wall_shift=cross(p, 0.0) - cross(p0, 0.0))
    resid = E_of(np.where(win, p, p0), np.where(win, v, 0)) - Ew
    pred = ((1 - R_lin) * kL - (1 + R_lin) * kH) / omega
    out = dict(kind=kind, omega=omega, A=A, R_lin=R_lin, E_in=E_in, dP_window=dP_win, dP_flux=flux, pred_dP_over_E=pred,
               dP_over_E=dP_win / E_in, window_residual_energy=resid, t_end=t_end, **sh)
    out["reversed"] = bool(dP_win < 0 and flux < 0); out["ordinary"] = bool(dP_win > 0 and flux > 0)
    print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in out.items()}), flush=True)
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    t0 = time.time(); out = dict(experiment="E288")
    e275 = json.load(open(os.path.join(ROOT, "DATA", "E275_reflective_walls.json")))
    xf, pf, res3 = relax_fine("three"); out["fine_profile_residual"] = res3
    tension = float(np.sum(np.gradient(pf, xf[1] - xf[0])**2) * (xf[1] - xf[0])); out["tension"] = tension
    # E288a
    ref = {round(r["omega"], 4): r["R_lin"] for r in e275["runs"]}
    sc = e275["scan"]; idx = np.linspace(0, len(sc) - 1, 10).astype(int)
    for i in idx: ref[round(sc[i]["omega"], 4)] = sc[i]["R"]
    cmp_ = []
    for om, Rref in sorted(ref.items()):
        R, T, a, b = R_of_omega(xf, pf, om, "three")
        cmp_.append(dict(omega=om, R_E275=Rref, R_E288=R, T_E288=T, unitarity=R + T, rel=abs(R - Rref) / max(Rref, 1e-300)))
    out["E288a_rows"] = cmp_; out["E288a"] = bool(all(c["rel"] < 0.02 for c in cmp_))
    out["E288a_masses_from_profile"] = [a, b]
    print("E288a", out["E288a"], [(c["omega"], round(c["R_E275"], 6), round(c["R_E288"], 6)) for c in cmp_], flush=True)
    # E288b frequency selection
    e275om = sorted(set(round(r["omega"], 4) for r in e275["runs"]))
    grid = np.round(np.arange(1.55, 4.0 + 1e-9, 0.01), 2)
    def Rstar(om): kL = math.sqrt(om * om - mL * mL); kH = math.sqrt(om * om - mH * mH); return (kL - kH) / (kL + kH)
    Rg = {float(om): R_of_omega(xf, pf, float(om), "three")[0] for om in grid}
    excl = lambda om: any(abs(om - o) <= 0.03 + 1e-9 for o in e275om)
    above = [1.60, 2.00, 2.40]
    for om in grid:
        if om > 2.55 and not excl(om) and Rg[float(om)] > 3 * Rstar(om): above.append(float(om)); break
    below = []
    for om in grid:
        if om >= 2.95 and not excl(om) and Rg[float(om)] < 0.1 * Rstar(om) and all(abs(om - b) >= 0.15 - 1e-9 for b in below):
            below.append(float(om))
        if len(below) == 4: break
    out["R_grid"] = {str(k): v for k, v in Rg.items()}; out["arms"] = dict(ABOVE=above, BELOW=below)
    out["excluded_check"] = dict(above=[excl(o) for o in above], below=[excl(o) for o in below])
    print("arms", above, below, [round(Rg.get(o, R_of_omega(xf, pf, o, 'three')[0]), 6) for o in above + below], flush=True)
    x, p0, resg = profile_on_grid("three", xf, pf); out["grid_profile_residual"] = resg
    xk, pk, resk = relax_fine("kink"); xg, pk0, resgk = profile_on_grid("kink", xk, pk); out["kink_residuals"] = [resk, resgk]
    jobs = []
    for om in above + below:
        Rl = R_of_omega(xf, pf, om, "three")[0]
        for A in (0.03, 0.05, 0.1): jobs.append(("three", om, A, x, p0, Rl))
    for om in (1.8, 2.2, 2.6, 3.0):
        Rl = R_of_omega(xk, pk, om, "kink")[0]
        for A in (0.03, 0.05): jobs.append(("kink", om, A, xg, pk0, Rl))
    with Pool(4) as pl: runs = pl.map(run_packet, jobs)
    out["runs"] = runs
    ab = [r for r in runs if r["kind"] == "three" and r["omega"] in above]; bl = [r for r in runs if r["kind"] == "three" and r["omega"] in below]
    ct = [r for r in runs if r["kind"] == "kink"]
    out["n_reversed_above"] = sum(r["reversed"] for r in ab); out["n_ordinary_below"] = sum(r["ordinary"] for r in bl)
    out["n_ordinary_control"] = sum(r["ordinary"] for r in ct)
    out["E288b"] = bool(out["n_reversed_above"] >= 10 and out["n_ordinary_below"] >= 10)
    out["E288c"] = bool(out["n_ordinary_control"] >= 7)
    d = [r for r in ab + bl if r["A"] == 0.03]
    out["E288d_n"] = sum(abs(r["dP_over_E"] - r["pred_dP_over_E"]) < 0.3 * abs(r["pred_dP_over_E"]) for r in d); out["E288d"] = bool(out["E288d_n"] >= 6)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E288_recoil_independent.json"), "w"), indent=1)
    print({k: out[k] for k in ("E288a", "E288b", "E288c", "E288d", "n_reversed_above", "n_ordinary_below", "n_ordinary_control", "E288d_n")}, flush=True)
